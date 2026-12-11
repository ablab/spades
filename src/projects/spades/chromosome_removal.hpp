//***************************************************************************
//* All Rights Reserved
//* See file LICENSE for details.
//****************************************************************************

#pragma once

#include "pipeline/stage.hpp"

#include <string>

namespace debruijn_graph {

class ChromosomeRemoval : public spades::AssemblyStage {
public:
    ChromosomeRemoval(size_t ext_limit = 0)
            : AssemblyStage("Chromosome Removal", "chromosome_removal"),
              id_storage_(ext_limit == 0
                          ? "chromosome_removal"
                          : "chromosome_removal_" + std::to_string(ext_limit)),
              ext_limit_(ext_limit) {
        id_ = id_storage_.c_str();
    }

    void run(graph_pack::GraphPack &gp, const char *) override;

private:
    std::string id_storage_;
    size_t ext_limit_;
    DECL_LOGGER("ChromosomeRemoval");
};
}
