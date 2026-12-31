//***************************************************************************
//* Copyright (c) 2026 SPAdes team
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#pragma once

#include "pipeline/stage.hpp"

namespace debruijn_graph {

class BarcodeMapConstructionStage : public spades::AssemblyStage {
public:
    BarcodeMapConstructionStage()
            : AssemblyStage("Barcode map construction", "barcode_map_construction") {}

    void run(graph_pack::GraphPack &gp, const char *) override;
};

} // namespace debruijn_graph
