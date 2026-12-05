//***************************************************************************
//* Copyright (c) 2026 SPAdes team
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#include "barcode_index_construction.hpp"

#include "barcode_index/barcode_index_construction.hpp"
#include "configs/config_struct.hpp"
#include "pipeline/graph_pack.hpp"
#include "pipeline/graph_pack_helpers.h"
#include "pipeline/sequence_mapper_gp_api.hpp"

namespace debruijn_graph {

void BarcodeMapConstructionStage::run(graph_pack::GraphPack &gp, const char *) {
    // Only one read-cloud library is supported; this is checked before the pipeline starts
    for (const auto &lib : cfg::get().ds.reads.libraries()) {
        if (!barcode_index::IsReadCloudLibrary(lib))
            continue;

        INFO("Building barcode index for library #" << lib.data().lib_index);
        EnsureBasicMapping(gp);
        auto mapper = MapperInstance(gp);
        auto &index = gp.get_mutable<barcode_index::FrameBarcodeIndex<Graph>>();
        barcode_index::ConstructBarcodeIndex(index, lib, gp.get<Graph>(), *mapper,
                                             cfg::get().pe_params.read_cloud.frame_size,
                                             cfg::get().max_threads);

        auto stats = barcode_index::GetBarcodeIndexStats(index);
        INFO("Barcode index: " << stats.barcodes << " barcodes, "
             << stats.barcoded_reads << " barcoded read hits on " << index.size() << " edges");
        if (stats.barcodes == 0)
            WARN("No barcodes were found in library #" << lib.data().lib_index
                 << ". Check that 10x reads carry BX:Z: / BC:Z: tags, or that TELL-Seq reads have an index file");
    }
}

} // namespace debruijn_graph
