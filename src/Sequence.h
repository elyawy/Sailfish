#ifndef _SEQUENCE
#define _SEQUENCE


#include <stddef.h>
#include <cstdint>
#include <algorithm>
#include <iostream>
#include <vector>
// #include <list>
#include <numeric>
#include <iterator>

#include "SuperSequence.h"
#include "Event.h"

// TODO: retrieve the rateCategories from the Blocks following the application of the events.
// assign the rateCategories to the column within the SuperSequence.


struct CompressedSequence {
    std::vector<std::pair<uint32_t, uint32_t>> runs; // (start_position, length)
    size_t uncompressedSize = 0;
};

template<typename RngType = std::mt19937_64, typename BlockTreeType = BlockTree>
class Sequence
{
    using SuperSeqType = SuperSequence<RngType, BlockTreeType>;
    // using iteratorType = typename std::list<typename SuperSeqType::columnContainer>::iterator;
    using iteratorType = typename plf::list<typename SuperSeqType::columnContainer>::iterator;
    using SequenceType = std::vector<iteratorType>;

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

    void initSequence() {
        auto superSeqIterator = _superSequence->begin();

        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _rateCategories.reserve(_superSequence->size());
        }

        while (superSeqIterator != _superSequence->end()) {
            if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
                // Sample and assign rate category to the column
                size_t category = _superSequence->sampleRootCategory();
                // (*superSeqIterator).rateCategory = category;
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

        size_t randomPos = _superSequence->getRandomSequencePosition();
        _parent = parentSeq;

        if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
            _superSequence->initBlockTree(parentSeq->size(), parentSeq->_rateCategories);
        } else {
            _superSequence->initBlockTree(parentSeq->size());
        }

        for (const auto& ev: eventlist) {
            _superSequence->logEventInBlockTree(ev);
        }

        const auto& parentRuns = parentSeq->_sequence.runs;
        _sequence.runs.reserve(parentRuns.size() + 2 * eventlist.size());
        size_t run = 0;       // current parent run
        size_t runBegin = 0;  // parent sites before that run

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

            // kept sites: copy slices of the parent runs
            for (size_t pos = position, remaining = length; remaining > 0;) {
                while (pos >= runBegin + parentRuns[run].second) {
                    runBegin += parentRuns[run].second;
                    ++run;
                }
                size_t offset = pos - runBegin;
                size_t start = parentRuns[run].first + offset;
                size_t count = std::min(remaining, parentRuns[run].second - offset);

                if (_isSaveSequence) {
                    for (size_t id = start; id < start + count; ++id) {
                        _superSequence->referencePosition(_superSequence->getIteratorByPosition(id), _isLeafSequence);
                    }
                }
                appendRun(start, count);
                pos += count;
                remaining -= count;
            }

            if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
                _rateCategories.insert(_rateCategories.end(),
                    parentSeq->_rateCategories.begin() + position,
                    parentSeq->_rateCategories.begin() + position + length);
            }

            if (insertion == 0) continue;

            // insert point in the SuperSequence
            iteratorType superSeqIterator;
            if (!_sequence.runs.empty()) {
                const auto& [start, count] = _sequence.runs.back();
                superSeqIterator = _superSequence->getIteratorByPosition(start + count - 1);
                superSeqIterator++;
            } else {
                const Sequence* ancestor = parentSeq;
                while (ancestor->size() == 0) ancestor = ancestor->_parent;
                superSeqIterator = _superSequence->getIteratorByPosition(ancestor->_sequence.runs.front().first);
            }

            size_t firstNewId = randomPos;
            for (size_t i = 0; i < insertion; i++) {
                superSeqIterator = _superSequence->insertItemAtPosition(superSeqIterator, randomPos, _isSaveSequence, _isLeafSequence);

                if constexpr (std::is_same_v<BlockTreeType, BlockTreeWithRates>) {
                    size_t category = (*it).rateCategories[i];
                    (*superSeqIterator).setRateCategory(category);
                    _rateCategories.push_back(category);
                }

                superSeqIterator++;
                randomPos = _superSequence->incrementRandomSequencePosition();
            }
            appendRun(firstNewId, insertion);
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


    ~Sequence() {
    }
};


#endif 
