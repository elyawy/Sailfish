#include <cstdio>
// #include <list>
#include "../libs/plf_list/plf_list.h"
#include <iterator> 
#include <cstddef> 
#include <limits>

#include "BlockTree.h"

#include "BlockTreeWithRates.h"
#include "SimulationContext.h"

// TODO: add the rateCategory assignment that should be passed from the Sequence object.

template<typename RngType = std::mt19937_64, typename BlockTreeType = BlockTree>
class SuperSequence {
public:
    struct columnContainer {
    // Phase 1 (build):  raw sequence position (1…N), never 0, never reaches 2^56
    // Phase 2 (output): overwritten by setAbsolutePositions() to hold absolute MSA index
    // High bits encode flags — safe because biological positions never approach 2^56
    //
    //  bit 63     : OUTPUT_BIT  — this site appears in at least one written row
    //  bits 55-62 : RATE_BITS   — rate category (0-255)
    //  bits  0-54 : position / absolutePosition

        uint64_t _data = 0;

        static constexpr uint64_t OUTPUT_BIT = uint64_t(1) << 63;
        static constexpr uint64_t RATE_SHIFT = 55;
        static constexpr uint64_t RATE_MASK  = uint64_t(0xFF) << 55;
        static constexpr uint64_t POS_MASK   = ~(OUTPUT_BIT | RATE_MASK);

        // Constructors
        columnContainer() = default;
        explicit columnContainer(uint64_t pos)
            : _data(pos & POS_MASK) {}
        columnContainer(uint64_t pos, uint8_t rate, bool isOut)
            : _data((pos & POS_MASK)
                | (uint64_t(rate) << RATE_SHIFT)
                | (isOut ? OUTPUT_BIT : 0)) {}

        // Position accessors — valid meaning changes after setAbsolutePositions()
        uint64_t position()         const { return _data & POS_MASK; }
        void   setPosition(uint64_t pos)  { _data = (_data & ~POS_MASK) | (pos & POS_MASK); }

        // absolutePosition is an alias for position() post-setAbsolutePositions()
        uint64_t absolutePosition() const { return _data & POS_MASK; }

        // isOutput flag
        bool isOutput()           const { return _data & OUTPUT_BIT; }
        void setOutput()                { _data |= OUTPUT_BIT; }

        // Rate category (if enabled)
        uint8_t rateCategory()    const { return (_data & RATE_MASK) >> RATE_SHIFT; }
        void setRateCategory(uint8_t c) {
            _data = (_data & ~RATE_MASK) | (uint64_t(c) << RATE_SHIFT);
        }
    };
    
    // using SequenceType = std::list<columnContainer>;
    using SequenceType = plf::list<columnContainer>;
private:
    SequenceType _sequence;
    std::vector<typename SequenceType::iterator> _positionToIterator;
    size_t _nextSiteCounter;
    size_t _leafNum;
    size_t _outputLength;
    size_t _originalSequenceSize;

    BlockTreeType _blocks;
    RngType & _rng;

    CategorySampler* _rateCategorySampler;
    std::shared_ptr<std::vector<uint8_t>> _msaRateCategories;

public:
    SuperSequence<RngType, BlockTreeType>(size_t sequenceSize, SimulationContext<RngType> &simContext):
         _rng(simContext.getRng()),
         _rateCategorySampler(simContext.getCategorySampler())
         {
        _originalSequenceSize = sequenceSize;
        _outputLength = 0;
        _leafNum = 0;
        _positionToIterator.resize(sequenceSize + 1);

        for (size_t i = 1; i <= sequenceSize; ++i) {
            columnContainer column(i); // = {i, std::numeric_limits<size_t>::max(), false};
            _sequence.push_back(column);
            _positionToIterator[i] = std::prev(_sequence.end());
        }
        _nextSiteCounter = sequenceSize + 1;
    }

    // mark a site as present in a written row
    void referencePosition(typename SequenceType::iterator position) {
        if (!(*position).isOutput()) {
            (*position).setOutput();
            ++_outputLength;
        }
    }

    // PROTOTYPE: flat lookup position-id -> absolute MSA column (filled in setAbsolutePositions)
    std::vector<uint32_t> _absByPos;
    const std::vector<uint32_t>& getAbsByPos() const { return _absByPos; }
    // position-id -> output column (columns absent from all written rows are dropped)
    std::vector<uint32_t> _outByPos;
    const std::vector<uint32_t>& getOutByPos() const { return _outByPos; }
    size_t getOutputSequenceLength() const { return _outputLength; }

    std::vector<size_t> setAbsolutePositions() {
        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _msaRateCategories = std::make_shared<std::vector<uint8_t>>(_sequence.size());
        }
        std::vector<size_t> rootPositions(_originalSequenceSize, SIZE_MAX);
        _absByPos.assign(_positionToIterator.size() + 1, UINT32_MAX);
        _outByPos.assign(_positionToIterator.size() + 1, UINT32_MAX);
        size_t i = 0, kept = 0;
        for (auto &column: _sequence) {
            // column.absolutePosition = i;
            size_t currentPosition = column.position();
            _absByPos[currentPosition] = (uint32_t)i;
            if (column.isOutput()) _outByPos[currentPosition] = (uint32_t)kept++;
            column.setPosition(i);
            if (currentPosition <= _originalSequenceSize) {
                rootPositions[currentPosition - 1] = i;
            }
            if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
               (*_msaRateCategories)[i] = column.rateCategory();
            }
            ++i;

        }
        return rootPositions;
    }

    typename SequenceType::iterator insertItemAtPosition(typename SequenceType::iterator position, size_t item, bool isOutput) {
        // std::cout << "INSERT POS: " << *position << " " << item << "\n";
        // printSequence();
        // columnContainer newColumn = {item, std::numeric_limits<size_t>::max(), false};
        columnContainer newColumn(item);

        if (isOutput) {
            newColumn.setOutput();
            ++_outputLength;
        }
        auto inserted_iterator = _sequence.insert(position ,newColumn);
        _positionToIterator.push_back(inserted_iterator);

        return inserted_iterator;
    }


    typename SequenceType::iterator begin() {
        return _sequence.begin();
    }

    typename SequenceType::iterator end() {
        return _sequence.end();
    }

    size_t size() {
        return _sequence.size();
    }


    size_t getRandomSequencePosition() {
        // std::cout << "get random pos: " << _randomSequenceCounter << "\n";
        return _nextSiteCounter;
    }


    size_t incrementRandomSequencePosition() {
        size_t positionToReturn = ++_nextSiteCounter;
        // std::cout << "inceremted random pos: " << positionToReturn << "\n";
        return positionToReturn;
    }

    size_t incrementLeafNum() {
        size_t leafToReturn = ++_leafNum;
        // std::cout << "inceremted random pos: " << positionToReturn << "\n";
        return leafToReturn;
    }

    // every site belongs to some node, so every site is a column of the full simulation
    size_t getMsaSequenceLength() {
        return _sequence.size();
    }


    typename SequenceType::iterator getIteratorByPosition(size_t position) {
        return _positionToIterator[position];
    }


    void printSequence() {
        for (auto &item: _sequence) {
            std::cout << item.position()  << " ";
        }
        std::cout << "\n";
    }

    bool checkSequenceValidity() {
        
        for (size_t i = 1; i < _nextSiteCounter; i++)
        {
            size_t numberOfAppearances = 0;
            for (auto j: _sequence) {
                if (i==j.position()) numberOfAppearances++;

            }
            if (numberOfAppearances!=1) {
                std::cout << "position " << i << " appears " << numberOfAppearances << " times\n";
                return false;
            }
        }
        return true;
    }

    void initBlockTree(size_t seqLength){ 
            _blocks.initTree(seqLength);
    }


    void initBlockTree(size_t seqLength, const std::vector<uint8_t> &rootRates){ 
        _blocks.initTree(seqLength, rootRates);
    }


    void logEventInBlockTree(Event ev) {
        // Conditional handling based on BlockTreeType
        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _blocks.handleEvent(ev, *_rateCategorySampler, _rng);
        } else {
            // Simple BlockTree doesn't need sampler/rng
            _blocks.handleEvent(ev.type, ev.position, ev.length);
        }
    }

    BlockTreeType& getBlockTree(){ return _blocks;}


    size_t sampleRootCategory() {
        if (_rateCategorySampler == nullptr) {
            errorMsg::reportError("Category sampler is nullptr, Please assign a valid sampler to the simulation context\n");
        }
        return _rateCategorySampler->drawSample(_rng);
    }

    std::shared_ptr<std::vector<uint8_t>> getMsaRateCategories() const {
        return _msaRateCategories;  // shared_ptr copy, increments ref count
    }



    ~SuperSequence() {
        _sequence.clear();
    };
};