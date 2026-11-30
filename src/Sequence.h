#ifndef _SEQUENCE
#define _SEQUENCE


#include <stddef.h>
#include <cstdint>
#include <algorithm>
#include <iostream>
#include <vector>

#include "SuperSequence.h"
#include "Event.h"

struct CompressedSequence {
    std::vector<std::pair<uint32_t, uint32_t>> runs; // (start_id, length)
    size_t uncompressedSize = 0;
};

template<typename RngType = std::mt19937_64, typename BlockTreeType = BlockTree>
class Sequence
{
    using SuperSeqType = SuperSequence<RngType, BlockTreeType>;
    using iteratorType = typename plf::list<typename SuperSeqType::columnContainer>::iterator;

    // Position inside the parent runs. Blocks arrive in parent order, so it only moves forward.
    // e.g. parent (1,10), delete IDs 4-5, insert 2 sites after ID 8 -> child (1,3) (6,3) (11,2) (9,2)
    struct RunCursor {
        size_t run = 0;       // current parent run
        size_t runBegin = 0;  // parent sites before that run
    };

private:
    SuperSeqType* _superSequence;
    bool _isSaveSequence;
    bool _isLeafSequence = false;

    CompressedSequence _sequence;
    const Sequence* _parent;
    std::vector<uint8_t> _rateCategories;

public:

    // isLeafSeq: only pass true when leaf references should be tracked (leaves-only output mode)
    Sequence(SuperSeqType& superSeq, bool isSaveSeq, bool isLeafSeq = false) : 
        _superSequence(&superSeq), _isSaveSequence(isSaveSeq), _isLeafSequence(isLeafSeq) {}


    void initSequence() {
        auto superSeqIterator = _superSequence->begin();

        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _rateCategories.reserve(_superSequence->size());
        }

        while (superSeqIterator != _superSequence->end()) {
            if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
                // Sample and assign rate category to the column
                size_t category = _superSequence->sampleRootCategory();
                (*superSeqIterator).setRateCategory(category);
                _rateCategories.push_back(category);
            }

            if (_isSaveSequence) _superSequence->referencePosition(superSeqIterator, _isLeafSequence);
            superSeqIterator++;
        }
        appendRun(1, _superSequence->size());
    }


    void generateSequence (const EventSequence &eventlist,const Sequence *parentSeq) {

        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _rateCategories.reserve(parentSeq->size());
        }

        size_t nextId = _superSequence->getRandomSequencePosition();
        _parent = parentSeq;

        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _superSequence->initBlockTree(parentSeq->size(), parentSeq->_rateCategories);
        } else {
            _superSequence->initBlockTree(parentSeq->size());
        }

        for (const auto& ev: eventlist) {
            _superSequence->logEventInBlockTree(ev);
        }

        _sequence.runs.reserve(parentSeq->_sequence.runs.size() + 2 * eventlist.size());
        RunCursor cursor;

        auto& blocks  = _superSequence->getBlockTree();

        for (auto it = blocks.begin(); it != blocks.end(); ++it) {
            size_t position = it.key();
            size_t length = (*it).length;
            size_t insertion = (*it).insertion;

            if (position==0 && length==1 && insertion==0) {
                continue;
            }

            if (position!=0) {
                position--;
            } else {
                length--;
            }

            copyParentSites(*parentSeq, cursor, position, length);

            if (insertion > 0) {
                insertSites(findInsertPoint(*parentSeq), *it, nextId);
            }
        }

        if (_isSaveSequence) _superSequence->incrementLeafNum();
    }

    SuperSeqType* getSuperSequence() {
        return _superSequence;
    }


    size_t size() const {
        return _sequence.uncompressedSize;
    }

    const CompressedSequence& compressed() const {
        return _sequence;
    }


private:
    void appendRun(size_t start, size_t length) {
        if (length == 0) return;
        auto& runs = _sequence.runs;
        if (!runs.empty() && runs.back().first + runs.back().second == start) {
            runs.back().second += static_cast<uint32_t>(length);
        } else {
            runs.push_back({static_cast<uint32_t>(start), static_cast<uint32_t>(length)});
        }
        _sequence.uncompressedSize += length;
    }

    // Append parent sites [position, position + length) to this sequence.
    void copyParentSites(const Sequence& parent, RunCursor& cursor, size_t position, size_t length) {
        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _rateCategories.insert(_rateCategories.end(),
                parent._rateCategories.begin() + position,
                parent._rateCategories.begin() + position + length);
        }

        const auto& runs = parent._sequence.runs;
        while (length > 0) {
            while (position >= cursor.runBegin + runs[cursor.run].second) {
                cursor.runBegin += runs[cursor.run].second;
                ++cursor.run;
            }
            size_t offset = position - cursor.runBegin;
            size_t start = runs[cursor.run].first + offset;
            size_t count = std::min(length, runs[cursor.run].second - offset);

            if (_isSaveSequence) {
                for (size_t id = start; id < start + count; ++id) {
                    _superSequence->referencePosition(_superSequence->getIteratorByPosition(id), _isLeafSequence);
                }
            }
            appendRun(start, count);
            position += count;
            length -= count;
        }
    }

    // Where new sites go in the SuperSequence: right after the last site added so far.
    // If there is none yet: before the first site of the nearest non-empty ancestor.
    iteratorType findInsertPoint(const Sequence& parent) const {
        if (!_sequence.runs.empty()) {
            const auto& [start, count] = _sequence.runs.back();
            auto insertPoint = _superSequence->getIteratorByPosition(start + count - 1);
            return ++insertPoint;
        }
        const Sequence* ancestor = &parent;
        while (ancestor->size() == 0) ancestor = ancestor->_parent;
        return _superSequence->getIteratorByPosition(ancestor->_sequence.runs.front().first);
    }

    // Insert the new sites of a block before insertPoint. Their IDs are consecutive.
    template<typename BlockType>
    void insertSites(iteratorType insertPoint, const BlockType& block, size_t& nextId) {
        const size_t firstNewId = nextId;
        for (size_t i = 0; i < block.insertion; i++) {
            insertPoint = _superSequence->insertItemAtPosition(insertPoint, nextId, _isSaveSequence, _isLeafSequence);

            if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
                size_t category = block.rateCategories[i];
                (*insertPoint).setRateCategory(category);
                _rateCategories.push_back(category);
            }

            insertPoint++;
            nextId = _superSequence->incrementRandomSequencePosition();
        }
        appendRun(firstNewId, block.insertion);
    }
};


#endif 
