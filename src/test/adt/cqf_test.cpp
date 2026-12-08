
//***************************************************************************
//* Copyright (c) 2026 SPAdes team
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#include "adt/cqf.hpp"

#include <atomic>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

TEST(CQF, InsertReturnsFalseWhenFull) {
    // Tiny filter; fill past the 95% refuse threshold.
    qf::cqf cqf(/*maxn*/ 64);
    uint64_t key = 1;
    size_t inserted = 0;
    while (cqf.add(key, 1, /*lock*/ false, /*spin*/ true)) {
        ++inserted;
        ++key;
        ASSERT_LT(inserted, cqf.slots() + 10) << "insert never refused";
    }
    EXPECT_TRUE(cqf.full() || cqf.occupied_slots() >= cqf.slots() - cqf.slots() / 20);
    // Further inserts must keep failing without corrupting metadata.
    EXPECT_FALSE(cqf.add(key + 1000, 1, false, true));
    EXPECT_GE(cqf.occupied_slots(), inserted > 0 ? 1u : 0u);
}

TEST(CQF, AddCappedStopsAtCap) {
    qf::cqf cqf(/*maxn*/ 1024);
    const uint64_t key = 42;
    const uint64_t cap = 2;
    EXPECT_TRUE(cqf.add_capped(key, cap, false, true));
    EXPECT_EQ(cqf.lookup(key), 1u);
    EXPECT_TRUE(cqf.add_capped(key, cap, false, true));
    EXPECT_EQ(cqf.lookup(key), 2u);
    // Already at cap: success, count unchanged.
    EXPECT_TRUE(cqf.add_capped(key, cap, false, true));
    EXPECT_EQ(cqf.lookup(key), 2u);
}

TEST(CQF, MergeReportsFailureWhenFull) {
    qf::cqf dest(/*maxn*/ 64);
    qf::cqf src(/*maxn*/ 64);
    // Fill dest near capacity.
    for (uint64_t k = 1; dest.add(k, 1, false, true); ++k) {
    }
    ASSERT_TRUE(dest.full() || dest.occupied_slots() > 0);
    EXPECT_TRUE(src.add(999999, 1, false, true));
    // Merging into a full dest must fail rather than silently drop.
    EXPECT_FALSE(dest.merge(src));
}

TEST(CQF, MTCappedInsertsNoKeyLoss) {
    // Size generously so we stay under 95% while stressing capped MT inserts.
    const size_t nkeys = 20000;
    qf::cqf cqf(/*maxn*/ size_t(nkeys * 1.2) + 1);
    const uint64_t cap = 2;
    std::atomic<bool> failed{false};

    auto worker = [&](uint64_t begin, uint64_t end) {
        for (uint64_t k = begin; k < end; ++k) {
            // Two capped adds per key from potentially different threads.
            if (!cqf.add_capped(k, cap, /*lock*/ true, /*spin*/ true))
                failed.store(true, std::memory_order_relaxed);
            if (!cqf.add_capped(k, cap, /*lock*/ true, /*spin*/ true))
                failed.store(true, std::memory_order_relaxed);
        }
    };

    const unsigned nthreads = 4;
    std::vector<std::thread> threads;
    const uint64_t chunk = nkeys / nthreads;
    for (unsigned t = 0; t < nthreads; ++t) {
        uint64_t b = t * chunk;
        uint64_t e = (t + 1 == nthreads) ? nkeys : b + chunk;
        threads.emplace_back(worker, b, e);
    }
    for (auto &th : threads)
        th.join();

    EXPECT_FALSE(failed.load());
    EXPECT_FALSE(cqf.full());
    for (uint64_t k = 0; k < nkeys; k += 97) {
        EXPECT_EQ(cqf.lookup(k), cap) << "key " << k;
    }
}
