#ifndef ___SUBSTITUTION_SIMULATOR_H
#define ___SUBSTITUTION_SIMULATOR_H
#include <optional>

#include "../libs/Phylolib/includes/definitions.h"
#include "../libs/Phylolib/includes/stochasticProcess.h"

#include "SimulationContext.h"
#include "MSA.h"
#include "modelFactory.h"
#include "CategorySampler.h"
#include "BranchTransitionProbabilities.h"


struct SimSequence {
    std::vector<ALPHACHAR> data;
    size_t _id;
    std::string _name;

    SimSequence() = default;
    SimSequence(size_t len) : data(len) {}

    ALPHACHAR& operator[](size_t i) { return data[i]; }
    const ALPHACHAR& operator[](size_t i) const { return data[i]; }
    size_t seqLen() const { return data.size(); }
	size_t id() const { return _id; }
	std::string name() const { return _name; }
	void setID(size_t id) { _id = id; }
	void setName(const std::string& name) { _name = name; }
};


template<typename RngType = std::mt19937_64,size_t AlphabetSize = 4>
class SubstitutionSimulator {
public:
	explicit SubstitutionSimulator(modelFactory& mFac, SimulationContext<RngType>& simContext): 
		_tree(simContext.getTree()), 
		_stochasticProcess(mFac.getStochasticProcess()), _alphabet(mFac.getAlphabet()), 
		_simContextPtr(&simContext), _nodesToSave(simContext.getNodesToSave()), _idToRowInMSA(simContext.getIdToRows()),
		_saveRates(false),
		_rateCategorySampler(mFac.getEffectiveTransitionMatrix(), mFac.getRateCategoryProbs()),
		_rng(simContext.getRng()),
		_finalMsaPath(""), _cacheBranchProbs(simContext.getCacheBranchProbs()),
		_branchtoCacheIndex{}, _nextCacheIndex(0) {

		// init filled with 0.0
		std::array<MDOUBLE, nearestHigherPowerOfTwo(AlphabetSize)> frequencies;
		frequencies.fill(0.0);
		for (int j = 0; j < AlphabetSize; ++j) {
			frequencies[j] = _stochasticProcess->freq(j);
			if constexpr (std::is_same_v<CharType, char>) {
				_charLookup[j] = _alphabet->fromInt(j)[0];  // string of length 1, just take the char
			} else {
				_charLookup[j] = _alphabet->fromInt(j);     // full 3-char codon string
			}
		}

		_frequencySampler = std::make_unique<DiscreteNDistribution<nearestHigherPowerOfTwo(AlphabetSize)>>(frequencies);
		_simulatedSequences = std::make_unique<SparseSequenceContainer>();
		if (_cacheBranchProbs) warmCache();
	}

	virtual ~SubstitutionSimulator() {
		if (_outputFile.is_open()) {
			_outputFile.close();
		}
	}

	void initSubstitionSim(modelFactory& mFac) {
		_stochasticProcess = mFac.getStochasticProcess();
		_alphabet = mFac.getAlphabet();

		std::array<MDOUBLE, nearestHigherPowerOfTwo(AlphabetSize)> frequencies;
		frequencies.fill(0.0);

		for (int j = 0; j < AlphabetSize; ++j) {
			frequencies[j] = _stochasticProcess->freq(j);
			if constexpr (std::is_same_v<CharType, char>) {
				_charLookup[j] = _alphabet->fromInt(j)[0];  // string of length 1, just take the char
			} else {
				_charLookup[j] = _alphabet->fromInt(j);     // full 3-char codon string
			}
		}

		_rateCategorySampler = CategorySampler(mFac.getEffectiveTransitionMatrix(), mFac.getRateCategoryProbs());
		_frequencySampler = std::make_unique<DiscreteNDistribution<nearestHigherPowerOfTwo(AlphabetSize)>>(frequencies);
		_simulatedSequences = std::make_unique<SparseSequenceContainer>();
		if (_cacheBranchProbs) {
			// clear existing cache
			_branchCache.clear();
			_branchtoCacheIndex.clear();
			_nextCacheIndex = 0;
			warmCache();
		}
    }


	void setSaveRates(bool saveRates) {
		_saveRates = saveRates;
	}

	void setPerSiteRateCategories(std::shared_ptr<const std::vector<uint8_t>> rateCategories) {
		_rateCategories = rateCategories;
		_ratesCategoriesSetExternally = true;
	}

	std::shared_ptr<const std::vector<uint8_t>> getPerSiteRateCategories() const {
		return _rateCategories;
	}


	void clearRatesVec() { 
		_siteRates.clear();
	}


	std::unique_ptr<SparseSequenceContainer> getSequenceContainer() {
		auto outputSequences = std::move(_simulatedSequences);
		_simulatedSequences = std::make_unique<SparseSequenceContainer>();
		return outputSequences;
	}


	std::vector<double> getSiteRates() { 
		return _siteRates;
	}

	void generateSubstitutionsAlongTree(int seqLength,
									    const std::string& rootString = "",
								        const std::vector<size_t>& rootPositionsInMSA = {}) {
		if (!_ratesCategoriesSetExternally) _rateCategories.reset(); // free memory of categories to not reuse by mistake in the next simulation if this object is reused.
		if (_rateCategories == nullptr) {
			auto newCategories = std::make_shared<std::vector<uint8_t>>(seqLength);
			for (int h = 0; h < seqLength; h++) {
            	(*newCategories)[h] = _rateCategorySampler.drawSample(_rng);
			}
			_rateCategories = newCategories;
        } else {
			// Use existing categories - just validate size
			if (_rateCategories->size() != seqLength) {
				std::cout << "Error: Provided rate categories vector has size " << _rateCategories->size() 
				          << " but expected " << seqLength << std::endl;
				errorMsg::reportError("Rate categories size mismatch");
			}
		}

		_siteRates.clear();
		if (_saveRates){
			_siteRates.resize(seqLength);
			for (int i = 0; i < seqLength; i++) {
				_siteRates[i] = _stochasticProcess->rates((*_rateCategories)[i]);
			}
		}
		
		_blockBufRow = SIZE_MAX;
		SimSequence rootSequence = generateRootSeq(seqLength);

		// if the root sequence is provided overwrite the generated root only at the positions specified in rootPositionsInMSA)
		if (!rootString.empty()) {
			for (size_t position = 0; position < rootPositionsInMSA.size(); position++) {
				if (rootPositionsInMSA[position] == SIZE_MAX) continue; // this means that this position in the root sequence is not represented in the MSA, so we can skip it
				rootSequence[rootPositionsInMSA[position]] = _alphabet->fromChar(rootString, position);
			}
		}


		if (_nodesToSave[_tree->getRoot()->id()]) {
			saveSequence(rootSequence);
		}

		mutateSeqRecuresively(rootSequence, _tree->getRoot());
		_ratesCategoriesSetExternally = false; // reset the flag after the simulation is done.
	}

	void mutateSeqRecuresively(const SimSequence& currentSequence, tree::nodeP currentNode) {
		if (currentNode->isLeaf()) return;
		for (auto &node: currentNode->getSons()) {
			SimSequence childSeq(currentSequence);
			childSeq.setID(node->id());
			childSeq.setName(node->name());
			mutateSeqAlongBranch(childSeq, node->dis2father());
			if (_nodesToSave[node->id()]) saveSequence(childSeq);
			mutateSeqRecuresively(childSeq, node);
		}
	}

	void setWriteFolder(const std::string &filePath) {
		_finalMsaPath = filePath;
		if (!filePath.empty()) {
			_outputFile.open(filePath, std::ios::out);  // open once
			if (!_outputFile.is_open()) {
				errorMsg::reportError("Could not open file " + filePath + " for writing MSA.");
			}
		}
	}


    void simulateAndWriteSubstitutions(
		size_t sequenceLength, 
		const std::string& filePath,
		const std::string& rootString = "", 
		const std::vector<size_t>& rootPositionsInMSA = {}) {

		if (rootPositionsInMSA.empty() && !rootString.empty()) {
            std::vector<size_t> dummyRootPositionsInMSA(sequenceLength);
            for (size_t i = 0; i < sequenceLength; i++) {
                dummyRootPositionsInMSA[i] = i;
            }
            simulateAndWriteSubstitutions(sequenceLength, filePath, rootString, dummyRootPositionsInMSA);
			return;
        }

        setWriteFolder(filePath);
        generateSubstitutionsAlongTree(sequenceLength, rootString, rootPositionsInMSA);
		_outputFile.close();
    }

    std::shared_ptr<SparseSequenceContainer> simulateSubstitutions(
		size_t sequenceLength,
		const std::string& rootString = "", 
		const std::vector<size_t>& rootPositionsInMSA = {}) {

		// generate dummy root positions vector if not provided
        // should be numbers 0 to sequenceLength-1 in order.
        if (rootPositionsInMSA.empty() && !rootString.empty()) {
            std::vector<size_t> dummyRootPositionsInMSA(sequenceLength);
            for (size_t i = 0; i < sequenceLength; i++) {
                dummyRootPositionsInMSA[i] = i;
            }
            return simulateSubstitutions(sequenceLength, rootString, dummyRootPositionsInMSA);
        }

        generateSubstitutionsAlongTree(sequenceLength, rootString, rootPositionsInMSA);

        return getSequenceContainer();
    }


    void setAlignedSequenceMap(MSA<RngType>& msa) {
        _msaPtr = &msa; _alignedSequenceMap = nullptr; _blockBufRow = SIZE_MAX;
    }


private:

	SimSequence generateRootSeq(int seqLength) {
		SimSequence rootSeq(seqLength);

		size_t rootID = _tree->getRoot()->id();
		for (int i = 0; i < seqLength; i++) {
			ALPHACHAR newChar = _frequencySampler->drawSample(_rng) - 1;
			rootSeq[i] = newChar;
		}
		rootSeq.setName(_tree->getRoot()->name());
		rootSeq.setID(_tree->getRoot()->id());
		return rootSeq;

	}

	void mutateSeqAlongBranch(SimSequence& currentSequence, const MDOUBLE& distToFather) {
		mutateEntireSeq(currentSequence, distToFather);
	}

	void mutateEntireSeq(SimSequence& currentSequence, const MDOUBLE& branchLength) {
		auto& rateCategories = (*_rateCategories);
		
		std::optional<BranchTransitionProbabilities<AlphabetSize>> localPijt;
		const BranchTransitionProbabilities<AlphabetSize>* pijtPtr;
		if (_cacheBranchProbs) {
			size_t branchID = _branchtoCacheIndex.at(branchLength);
			pijtPtr = &_branchCache[branchID].value();
		} else {
			localPijt.emplace(branchLength, *_stochasticProcess);
			pijtPtr = &(*localPijt);
		}
		const BranchTransitionProbabilities<AlphabetSize>& cachedPijt = *pijtPtr;		
		
		forEachSite(currentSequence, [&](size_t site) {
			ALPHACHAR parentChar = currentSequence[site];
			auto &Pijt = cachedPijt.getDistribution(rateCategories[site], parentChar);
			ALPHACHAR nextChar = Pijt.drawSample(_rng) - 1;
			currentSequence[site] = nextChar;
		});
	}



	// Calls action(site) for every site that is present in this sequence (all sites if there is no MSA).
	template<typename Action>
	void forEachSite(const SimSequence& sequence, Action&& action) {
		if (_msaPtr == nullptr) {
			for (size_t site = 0; site < sequence.seqLen(); ++site) action(site);
			return;
		}
		const size_t row = _idToRowInMSA[sequence.id()];
		if (_blockBufRow != row) { _msaPtr->fillRow(row, _blockBuf); _blockBufRow = row; }
		size_t site = 0;
		for (int blockSize : _blockBuf) {
			if (blockSize < 0) { site += (-blockSize); continue; }   // gap block
			for (int i = 0; i < blockSize; ++i) action(site++);
		}
	}

	// The characters of the present sites, without gaps.
	void collectCharacters(const SimSequence& sequence, std::string& characters) {
		characters.clear();
		forEachSite(sequence, [&](size_t site) { characters += _charLookup[sequence[site]]; });
	}

	void saveSequence(const SimSequence &currentSequence) {
		if (_finalMsaPath.size() > 0) {
			saveSequenceToDisk(currentSequence);
			return;
		}
		collectCharacters(currentSequence, _characters);
		_simulatedSequences->push_back(_characters);   // copy, so no spare capacity is kept
	}

	void saveSequenceToDisk(const SimSequence &currentSequence) {
		constexpr size_t charLen = (AlphabetSize <= 20) ? 1 : 3;
		collectCharacters(currentSequence, _characters);

		std::string outputString = ">" + currentSequence.name() + "\n";
		if (_msaPtr != nullptr) {
			// lay the characters out in output columns, filling in the gaps
			_msaPtr->fillRow(_idToRowInMSA[currentSequence.id()], _outBuf, true);
			size_t pos = 0;
			for (int blockSize : _outBuf) {
				if (blockSize < 0) outputString.append((-blockSize) * charLen, '-');
				else { outputString.append(_characters, pos, blockSize * charLen); pos += blockSize * charLen; }
			}
		} else {
			outputString += _characters;
		}
		outputString += "\n";
		_outputFile << outputString;
	}



	void warmCache() {
    	warmCacheRecursive(_tree->getRoot());
	}

	void warmCacheRecursive(tree::nodeP node) {
		for (auto& child : node->getSons()) {
			// cache the transition probabilities for this branch
			// the id should be based on the length of the branch.
			// So we make the key the branch length times 10^6.
			double branchLength = child->dis2father();
			if (_branchtoCacheIndex.find(branchLength) == _branchtoCacheIndex.end()) {
				BranchTransitionProbabilities<AlphabetSize> newProbs(branchLength, *_stochasticProcess);
				_branchCache.push_back(newProbs);
				_branchtoCacheIndex[branchLength] = _nextCacheIndex++;
			}
			warmCacheRecursive(child);
		}
	}



	tree* _tree;
	std::shared_ptr<const stochasticProcess> _stochasticProcess;
	const alphabet* _alphabet;

	const SimulationContext<RngType>* _simContextPtr;
	const std::vector<bool>& _nodesToSave;
	const std::vector<size_t>& _idToRowInMSA;
	bool _saveRates;

	std::shared_ptr<const std::vector<uint8_t>> _rateCategories = nullptr;
	bool _ratesCategoriesSetExternally = false;
	std::vector<double> _siteRates;
	std::unique_ptr<SparseSequenceContainer> _simulatedSequences;
	std::unique_ptr<DiscreteNDistribution<nearestHigherPowerOfTwo(AlphabetSize)>> _frequencySampler;

	CategorySampler _rateCategorySampler;
	std::string _finalMsaPath;

	using CharType = std::conditional_t<(AlphabetSize <= 20), char, std::string>;
	std::array<CharType, AlphabetSize> _charLookup;

	std::shared_ptr<const SparseMSA> _alignedSequenceMap = nullptr;

	RngType &_rng;
	std::ofstream _outputFile;

	MSA<RngType>* _msaPtr = nullptr;
	std::vector<int> _blockBuf; size_t _blockBufRow = SIZE_MAX;
	std::vector<int> _outBuf; // output-coordinate row (disk path)
	std::string _characters; // reused buffer
	bool _cacheBranchProbs;
	std::vector<std::optional<BranchTransitionProbabilities<AlphabetSize>>> _branchCache;
	std::unordered_map<double, size_t> _branchtoCacheIndex;
	size_t _nextCacheIndex = 0;

};

#endif