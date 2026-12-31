//***************************************************************************
//* Copyright (c) 2026 SPAdes team
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#pragma once

#include "barcode_index.hpp"
#include "barcode_index_builder.hpp"

#include "alignment/sequence_mapper.hpp"
#include "assembly_graph/core/graph.hpp"
#include "io/dataset_support/dataset_readers.hpp"
#include "library/library.hpp"

#include <string>
#include <unordered_set>
#include <vector>

namespace barcode_index {

inline bool IsReadCloudLibrary(const io::SequencingLibraryBase &lib) {
    return lib.is_read_cloud_lib();
}

inline void ConstructBarcodeIndex(FrameBarcodeIndex<debruijn_graph::Graph> &barcode_index,
                                  const io::SequencingLibraryBase &lib,
                                  const debruijn_graph::Graph &graph,
                                  const debruijn_graph::SequenceMapper<debruijn_graph::Graph> &mapper,
                                  size_t frame_size,
                                  unsigned nthreads) {
    VERIFY_MSG(IsReadCloudLibrary(lib), "Barcode index can only be built from read-cloud libraries");
    VERIFY_MSG(frame_size > 0, "Barcode index frame size must be positive");
    const std::vector<std::string> barcode_prefixes = {"BC:Z:", "BX:Z:"};

    barcode_index.Clear();
    FrameBarcodeIndexBuilder builder(graph, mapper, barcode_prefixes, frame_size, nthreads);
    if (lib.type() == io::LibraryType::TellSeqReads)
        builder.ConstructBarcodeIndex(io::tellseq_easy_readers(lib, false, 0), barcode_index, true);
    else
        builder.ConstructBarcodeIndex(io::paired_easy_readers(lib, false, 0), barcode_index, false);
}

struct BarcodeIndexStats {
    size_t barcodes = 0;
    size_t barcoded_reads = 0;
};

inline BarcodeIndexStats GetBarcodeIndexStats(const FrameBarcodeIndex<debruijn_graph::Graph> &barcode_index) {
    BarcodeIndexStats stats;
    std::unordered_set<BarcodeId> barcodes;
    for (auto it = barcode_index.cbegin(); it != barcode_index.cend(); ++it) {
        for (const auto &entry : it->second.GetDistribution()) {
            barcodes.insert(entry.first);
            stats.barcoded_reads += entry.second.GetCount();
        }
    }
    stats.barcodes = barcodes.size();
    return stats;
}

} // namespace barcode_index
