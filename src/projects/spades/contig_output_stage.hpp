//***************************************************************************
//* Copyright (c) 2023-2024 SPAdes team
//* Copyright (c) 2015-2022 Saint Petersburg State University
//* Copyright (c) 2011-2014 Saint Petersburg Academic University
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#pragma once

#include "pipeline/stage.hpp"

#include <map>
#include <string>

namespace debruijn_graph {


class ContigOutput : public spades::AssemblyStage {
public:
    enum class Kind {
        BinaryContigs,
        EdgeSequences,
        GFAGraph,
        FASTGGraph,
        FinalContigs,
        PlasmidContigs,
        Scaffolds
    };
    typedef std::map<Kind, std::string> OutputList;

    ContigOutput(OutputList list, std::string id = "contig_output")
            : AssemblyStage("Contig Output", "contig_output"),
              id_storage_(std::move(id)),
              outputs_(std::move(list)) {
        id_ = id_storage_.c_str();
    }

    void save(const graph_pack::GraphPack &, const std::filesystem::path &, const char *) const override { }
    void run(graph_pack::GraphPack &gp, const char *) override;

    bool constant() const override { return true; }
private:
    std::string id_storage_;
    OutputList outputs_;
};

}
