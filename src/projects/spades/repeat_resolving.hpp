//***************************************************************************
//* Copyright (c) 2023-2024 SPAdes team
//* Copyright (c) 2015-2022 Saint Petersburg State University
//* Copyright (c) 2011-2014 Saint Petersburg Academic University
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#pragma once

#include "pipeline/stage.hpp"

#include <string>

namespace debruijn_graph {

class RepeatResolution : public spades::AssemblyStage {
    std::string id_storage_;
    const bool preliminary_;
public:
    RepeatResolution(bool preliminary = false, std::string id = {})
            : AssemblyStage(preliminary ? "Preliminary Repeat Resolving" : "Repeat Resolving",
                            preliminary ? "repeat_resolving_preliminary" : "repeat_resolving"),
              id_storage_(id.empty()
                          ? (preliminary ? "repeat_resolving_preliminary" : "repeat_resolving")
                          : std::move(id)),
              preliminary_(preliminary) {
        id_ = id_storage_.c_str();
    }

    void load(graph_pack::GraphPack &, const std::filesystem::path &, const char *) override;
    void save(const graph_pack::GraphPack &, const std::filesystem::path &, const char *) const override;
    void run(graph_pack::GraphPack &gp, const char *) override;
};

}
