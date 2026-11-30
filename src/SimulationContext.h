#ifndef ___SIMULATION_CONTEXT_H
#define ___SIMULATION_CONTEXT_H

#include <vector>
#include <random>
#include "../libs/Phylolib/includes/tree.h"
#include "SimulationProtocol.h"
#include "CategorySampler.h"

typedef std::string SparseSequence;
typedef std::vector<SparseSequence> SparseSequenceContainer;



constexpr uint64_t PHI = 0x9e3779b97f4a7c15;

template<typename RngType = std::mt19937_64>
class SimulationContext {
public:
    SimulationContext(tree* t, size_t seed, SimulationProtocol* protocol = nullptr) 
        : _tree(t), _seed(seed), _rng(seed*PHI), 
          _nodesToSave(t->getNodesNum(), false), 
          _idToRow(t->getNodesNum(), SIZE_MAX),
          _protocol(protocol), _categorySampler(nullptr) {
            // By default, output leaves only
            setSaveLeaves();
          }

    tree* getTree() const { return _tree; }

    tree::nodeP getRoot() const { return _tree->getRoot(); }

    RngType& getRng() { return _rng; }
    
    size_t getSeed() const { return _seed; }
    
    void reseed(size_t seed) { 
        _seed = seed;
        _rng.seed(seed*PHI); 
    }


    
    // All nodes are always simulated and stored (one MSA row per node, in pre-order).
    // The setSave* methods only choose which of those rows are written out.
    void setSaveRoot() { 
        _nodesToSave[_tree->getRoot()->id()] = true;
        updateRows();
    }

    void setSaveLeaves() { selectNodes(false); }

    void setSaveAll() { selectNodes(true); }

    const std::vector<bool>& getNodesToSave() const { return _nodesToSave; }
    // node id -> row of that node in the MSA (all nodes)
    const std::vector<size_t>& getIdToRows() const { return _idToRow; }

    // MSA rows to write out
    const std::vector<size_t>& getOutputRows() const { return _outputRows; }

    size_t getNumberOfNodesToSave() const { return _outputRows.size(); }

    // names of the written rows
    const std::vector<std::string>& getNodeToSaveNames() const { return _nodeToSaveNames; }

    const tree::nodeP getRootNode() const { return _tree->getRoot(); }

    void setProtocol(SimulationProtocol* protocol) {
        _protocol = protocol;
    }

        // Getter - returns nullptr if not set
    SimulationProtocol* getProtocol() const { 
        return _protocol; 
    }

    void setCategorySampler(CategorySampler* categorySampler) {
        _categorySampler = categorySampler;
    }

    CategorySampler* getCategorySampler() {
        return _categorySampler;
    }

    bool getCacheBranchProbs() const { return _cacheBranchProbs; }
    void setCacheBranchProbs(bool cache) { _cacheBranchProbs = cache; }

private:
    void selectNodes(bool all) {
        selectNodesRecursive(_tree->getRoot(), all);
        updateRows();
    }

    void selectNodesRecursive(tree::nodeP node, bool all) {
        _nodesToSave[node->id()] = all || node->isLeaf();
        for (auto& child : node->getSons()) selectNodesRecursive(child, all);
    }

    void updateRows() {
        _outputRows.clear();
        _nodeToSaveNames.clear();
        size_t row = 0;
        updateRowsRecursive(_tree->getRoot(), row);
    }

    // pre-order: the same order in which the MSA builds its rows
    void updateRowsRecursive(tree::nodeP node, size_t& row) {
        _idToRow[node->id()] = row;
        if (_nodesToSave[node->id()]) {
            _outputRows.push_back(row);
            _nodeToSaveNames.push_back(node->name());
        }
        ++row;
        for (auto& child : node->getSons()) updateRowsRecursive(child, row);
    }



    tree* _tree;
    size_t _seed;
    RngType _rng;
    std::vector<bool> _nodesToSave;
    std::vector<size_t> _idToRow;
    std::vector<size_t> _outputRows;
    std::vector<std::string> _nodeToSaveNames;
    SimulationProtocol* _protocol;  // Can be nullptr
    CategorySampler* _categorySampler; // Can be nullptr
    bool _cacheBranchProbs = false; 
};
#endif