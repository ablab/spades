//***************************************************************************
//* Copyright (c) 2023-2025 SPAdes team
//* Copyright (c) 2019-2022 Saint Petersburg State University
//* All Rights Reserved
//* See file LICENSE for details.
//***************************************************************************

#include "graphio.hpp"
#include "test_utils.hpp"
#include "barcode_index/barcode_index.hpp"
#include "barcode_index/barcode_index_builder.hpp"
#include "barcode_index/barcode_index_construction.hpp"
#include "alignment/kmer_sequence_mapper.hpp"
#include "io/binary/read_cloud.hpp"
#include "random_graph.hpp"
#include "tmp_folder_fixture.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>

using namespace debruijn_graph;
using namespace barcode_index;

TEST(BarcodeIndex, BasicConstruction) {
    uint K = 55;
    Graph graph(K);
    size_t frame_size = 100;

    FrameBarcodeIndex<Graph> barcode_index(graph, frame_size);

    EXPECT_EQ(barcode_index.GetFrameSize(), frame_size);
    EXPECT_TRUE(barcode_index.empty());
    EXPECT_EQ(barcode_index.size(), 0);
}

TEST(BarcodeIndex, InitialFillMap) {
    uint K = 55;
    Graph graph(K);

    auto v1 = graph.AddVertex();
    auto v2 = graph.AddVertex();
    auto v3 = graph.AddVertex();

    Sequence seq1 = RandomSequence(100);
    Sequence seq2 = RandomSequence(150);

    auto e1 = graph.AddEdge(v1, v2, seq1);
    auto e2 = graph.AddEdge(v2, v3, seq2);

    size_t frame_size = 50;
    FrameBarcodeIndex<Graph> barcode_index(graph, frame_size);
    barcode_index.InitialFillMap();

    EXPECT_FALSE(barcode_index.empty());
    EXPECT_EQ(barcode_index.size(), graph.e_size());
    EXPECT_EQ(barcode_index.GetBarcodeNumber(e1), 0);
    EXPECT_EQ(barcode_index.GetBarcodeNumber(e2), 0);
}

TEST(BarcodeIndex, EdgeEntryConstruction) {
    uint K = 55;
    Graph graph(K);
    auto v1 = graph.AddVertex();
    auto v2 = graph.AddVertex();
    Sequence seq = RandomSequence(200);
    auto edge = graph.AddEdge(v1, v2, seq);

    size_t frame_size = 50;
    size_t edge_length = graph.length(edge);

    FrameEdgeEntry<Graph> entry(edge, edge_length, frame_size);

    EXPECT_EQ(entry.GetEdge(), edge);
    EXPECT_EQ(entry.GetFrameSize(), frame_size);
    EXPECT_EQ(entry.Size(), 0);
    size_t expected_frames = edge_length / frame_size + 1;
    EXPECT_EQ(entry.GetNumberOfFrames(), expected_frames);
}

TEST(BarcodeIndex, BarcodeInfoUpdate) {
    size_t num_frames = 10;
    FrameBarcodeInfo info(num_frames);

    EXPECT_EQ(info.GetCount(), 0);
    EXPECT_EQ(info.GetCovered(), 0);

    info.Update(3, 2, 4);

    EXPECT_EQ(info.GetCount(), 3);
    EXPECT_EQ(info.GetCovered(), 3);
    EXPECT_EQ(info.GetLeftMost(), 2);
    EXPECT_EQ(info.GetRightMost(), 4);

    info.Update(2, 5, 7);

    EXPECT_EQ(info.GetCount(), 5);
    EXPECT_EQ(info.GetCovered(), 6);
    EXPECT_EQ(info.GetLeftMost(), 2);
    EXPECT_EQ(info.GetRightMost(), 7);
}

TEST(BarcodeIndex, ConcurrentBufferIO) {
    uint K = 55;
    Graph graph(K);

    auto v1 = graph.AddVertex();
    auto v2 = graph.AddVertex();
    Sequence seq = RandomSequence(200);
    auto edge = graph.AddEdge(v1, v2, seq);

    size_t frame_size = 50;
    FrameConcurrentBarcodeIndexBuffer<Graph> buffer(graph, frame_size);
    buffer.InitialFillMap();

    FrameBarcodeIndex<Graph> barcode_index(graph, frame_size);
    barcode_index.InitialFillMap();

    EXPECT_EQ(buffer.GetFrameSize(), frame_size);

    BarcodeId barcode1 = 100;
    BarcodeId barcode2 = 200;
    Range range1(10, 60);
    Range range2(80, 120);
    buffer.InsertBarcode(barcode1, edge, 5, range1);
    buffer.InsertBarcode(barcode2, edge, 3, range2);

    barcode_index.Update(buffer);

    std::filesystem::path bmap_file = std::filesystem::temp_directory_path() / "test.bmap";
    io::binary::BarcodeMapperIO<Graph> io;
    io.Save(bmap_file, barcode_index);

    FrameBarcodeIndex<Graph> loaded_index(graph, 0);
    io.Load(bmap_file, loaded_index);

    EXPECT_EQ(loaded_index.GetFrameSize(), frame_size);
    EXPECT_EQ(loaded_index.size(), barcode_index.size());
    EXPECT_EQ(loaded_index.GetBarcodeNumber(edge), 2);
}

TEST(BarcodeIndex, BarcodeFiltering) {
    uint K = 55;
    Graph graph(K);

    auto v1 = graph.AddVertex();
    auto v2 = graph.AddVertex();
    Sequence seq = RandomSequence(200);
    auto edge = graph.AddEdge(v1, v2, seq);

    size_t frame_size = 50;
    FrameBarcodeIndex<Graph> barcode_index(graph, frame_size);
    barcode_index.InitialFillMap();

    FrameConcurrentBarcodeIndexBuffer<Graph> buffer(graph, frame_size);
    buffer.InitialFillMap();

    buffer.InsertBarcode(100, edge, 10, Range(0, 50));
    buffer.InsertBarcode(200, edge, 2, Range(60, 100));
    buffer.InsertBarcode(300, edge, 8, Range(150, 180));

    barcode_index.Update(buffer);

    EXPECT_EQ(barcode_index.GetBarcodeNumber(edge), 3);

    size_t trimming_threshold = 5;
    size_t gap_threshold = 100;
    barcode_index.Filter(trimming_threshold, gap_threshold);

    EXPECT_EQ(barcode_index.GetBarcodeNumber(edge), 1);
}

TEST(BarcodeIndex, BarcodeEncoder) {
    barcode_index::ConcurrentBufferFiller::BarcodeEncoder encoder(0);

    EXPECT_EQ(encoder.find_or_insert("ACGTA"), 0);
    EXPECT_EQ(encoder.find_or_insert("ACGTC"), 1);
    EXPECT_EQ(encoder.find_or_insert("ACGTGGG"), 2);
    EXPECT_EQ(encoder.find_or_insert("ACGTA"), 0);

    EXPECT_EQ(encoder.size(), 3);
}

TEST(BarcodeIndex, SimpleBarcodeInfo) {
    SimpleBarcodeInfo info(5, Range(10, 50));

    EXPECT_EQ(info.GetCount(), 5);
    EXPECT_EQ(info.GetRange().start_pos, 10);
    EXPECT_EQ(info.GetRange().end_pos, 50);

    info.Update(3, Range(5, 60));

    EXPECT_EQ(info.GetCount(), 8);
    EXPECT_EQ(info.GetRange().start_pos, 5);
    EXPECT_EQ(info.GetRange().end_pos, 60);

    SimpleBarcodeInfo other(2, Range(0, 40));
    info.Update(other);

    EXPECT_EQ(info.GetCount(), 10);
    EXPECT_EQ(info.GetRange().start_pos, 0);
    EXPECT_EQ(info.GetRange().end_pos, 60);
}


namespace {

// A toy read cloud dataset, with 10x read pairs simulated from a single 1kbp edge at 50bp intervals.
class ReadCloudFixture : public ::testing::Test, public TmpFolderFixture {
public:
    static constexpr size_t K = 55;
    static constexpr size_t READ_LENGTH = 100;
    static constexpr size_t FRAME_SIZE = 100;
    static constexpr unsigned MAPPING_K = 31;
    const std::vector<std::string> barcodes = {"AAAACCCCGGGGTTTT", "ACGTACGTACGTACGT", "TTTTGGGGCCCCAAAA"};

    ReadCloudFixture()
            : TmpFolderFixture("tmp_read_clouds"), graph(K) {
        auto v1 = graph.AddVertex();
        auto v2 = graph.AddVertex();
        genome = RandomSequence(1000);
        edge = graph.AddEdge(v1, v2, genome);
        WriteReads();
    }

    io::SequencingLibraryBase Library(io::LibraryType type) const {
        io::SequencingLibraryBase lib;
        lib.set_type(type);
        lib.set_orientation(io::LibraryOrientation::FR);
        if (type == io::LibraryType::TellSeqReads) {
            lib.push_back_paired(tmp_folder() / "tellseq_1.fastq", tmp_folder() / "tellseq_2.fastq");
            lib.push_back_aux(tmp_folder() / "tellseq_I1.fastq");
        } else {
            lib.push_back_paired(tmp_folder() / "10x_1.fastq", tmp_folder() / "10x_2.fastq");
        }
        return lib;
    }

    Graph graph;
    Sequence genome;
    EdgeId edge;

private:
    void WriteReads() {
        std::ofstream l10x(tmp_folder() / "10x_1.fastq"), r10x(tmp_folder() / "10x_2.fastq");
        std::ofstream lts(tmp_folder() / "tellseq_1.fastq"), rts(tmp_folder() / "tellseq_2.fastq"),
                      ats(tmp_folder() / "tellseq_I1.fastq");
        std::string qual(READ_LENGTH, 'I');
        size_t n = 0;
        for (size_t start = 0; start + 300 <= genome.size(); start += 50, ++n) {
            std::string left = genome.Subseq(start, start + READ_LENGTH).str();
            std::string right = (!genome.Subseq(start + 200, start + 300)).str();
            bool has_barcode = start + 350 <= genome.size();
            const std::string &bc = barcodes[n % barcodes.size()];
            std::string name = "r" + std::to_string(n);

            l10x << "@" << name << (has_barcode ? " BX:Z:" + bc : "") << "\n" << left << "\n+\n" << qual << "\n";
            r10x << "@" << name << (has_barcode ? " BX:Z:" + bc : "") << "\n" << right << "\n+\n" << qual << "\n";
            if (!has_barcode)
                continue;
            lts << "@" << name << "\n" << left << "\n+\n" << qual << "\n";
            rts << "@" << name << "\n" << right << "\n+\n" << qual << "\n";
            ats << "@" << name << "\n" << bc << "\n+\n" << std::string(bc.size(), 'I') << "\n";
        }
    }
};

}

TEST_F(ReadCloudFixture, ConstructFrom10x) {
    alignment::ShortKMerReadMapper mapper(graph, tmp_folder().string(), MAPPING_K, 1);
    FrameBarcodeIndex<Graph> index(graph, 0);
    ConstructBarcodeIndex(index, Library(io::LibraryType::Clouds10x), graph, mapper, FRAME_SIZE, 1);

    EXPECT_EQ(index.GetFrameSize(), FRAME_SIZE);
    auto stats = GetBarcodeIndexStats(index);
    EXPECT_EQ(stats.barcodes, barcodes.size());
    EXPECT_GT(stats.barcoded_reads, 0u);
}

TEST_F(ReadCloudFixture, TellSeqMatches10x) {
    alignment::ShortKMerReadMapper mapper(graph, tmp_folder().string(), MAPPING_K, 1);
    FrameBarcodeIndex<Graph> index10x(graph, 0), index_tellseq(graph, 0);
    ConstructBarcodeIndex(index10x, Library(io::LibraryType::Clouds10x), graph, mapper, FRAME_SIZE, 1);
    ConstructBarcodeIndex(index_tellseq, Library(io::LibraryType::TellSeqReads), graph, mapper, FRAME_SIZE, 1);

    auto stats10x = GetBarcodeIndexStats(index10x), stats_tellseq = GetBarcodeIndexStats(index_tellseq);
    EXPECT_EQ(stats_tellseq.barcodes, stats10x.barcodes);
    EXPECT_EQ(stats_tellseq.barcoded_reads, stats10x.barcoded_reads);
}

TEST_F(ReadCloudFixture, RebuildAndReloadReplaceIndex) {
    alignment::ShortKMerReadMapper mapper(graph, tmp_folder().string(), MAPPING_K, 1);
    auto lib = Library(io::LibraryType::Clouds10x);
    FrameBarcodeIndex<Graph> index(graph, 0);
    ConstructBarcodeIndex(index, lib, graph, mapper, FRAME_SIZE, 1);
    auto stats = GetBarcodeIndexStats(index);

    ConstructBarcodeIndex(index, lib, graph, mapper, FRAME_SIZE, 1);
    EXPECT_EQ(GetBarcodeIndexStats(index).barcoded_reads, stats.barcoded_reads);

    auto bmap = tmp_folder() / "index";
    io::binary::Save(bmap.string(), index);
    EXPECT_TRUE(io::binary::Load(bmap.string(), index));
    EXPECT_EQ(index.GetFrameSize(), FRAME_SIZE);
    EXPECT_EQ(GetBarcodeIndexStats(index).barcoded_reads, stats.barcoded_reads);
    EXPECT_EQ(GetBarcodeIndexStats(index).barcodes, stats.barcodes);
}

TEST(BarcodeIndex, ClearResetsFrameSize) {
    Graph graph(55);
    FrameBarcodeIndex<Graph> index(graph, 100);
    EXPECT_TRUE(index.IsBuilt());
    index.Clear();
    EXPECT_FALSE(index.IsBuilt());
    index.SetFrameSize(50);
    EXPECT_EQ(index.GetFrameSize(), 50u);
}
