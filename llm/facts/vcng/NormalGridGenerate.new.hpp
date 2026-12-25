#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <exception>
#include <mutex>
#include <span>
#include <stdexcept>
#include <vector>

#include <omp.h>
#include <opencv2/core/mat.hpp>
#include <vc_reader/zarr.hpp>
#include <vc_reader/array.hpp>

namespace vc::core::util {

enum class NormalGridSliceDirection { XY, XZ, YZ };

struct NormalGridSampledSlice {
    size_t sliceIndex = 0;
    size_t localSliceIndex = 0;
};

struct NormalGridSampledChunkPlan {
    size_t sourceChunkIndex = 0;
    size_t sourceSliceBegin = 0;
    size_t sourceSliceCount = 0;
    std::vector<NormalGridSampledSlice> sampledSlices;
};

inline size_t normalGridSliceAxis(NormalGridSliceDirection direction)
{
    switch (direction) {
    case NormalGridSliceDirection::XY: return 0;
    case NormalGridSliceDirection::XZ: return 1;
    case NormalGridSliceDirection::YZ: return 2;
    }
    return 0;
}

inline cv::Size normalGridSliceSize(
    const std::vector<size_t>& shape,
    NormalGridSliceDirection direction)
{
    if (shape.size() != 3) {
        throw std::runtime_error("normalGridSliceSize expects 3D ZYX shape");
    }

    switch (direction) {
    case NormalGridSliceDirection::XY:
        return cv::Size(static_cast<int>(shape[2]), static_cast<int>(shape[1]));
    case NormalGridSliceDirection::XZ:
        return cv::Size(static_cast<int>(shape[2]), static_cast<int>(shape[0]));
    case NormalGridSliceDirection::YZ:
        return cv::Size(static_cast<int>(shape[1]), static_cast<int>(shape[0]));
    }
    return cv::Size();
}

inline std::vector<NormalGridSampledChunkPlan> planNormalGridSampledChunks(
    const std::vector<size_t>& shape,
    const std::vector<size_t>& sourceChunkShape,
    NormalGridSliceDirection direction,
    int sparseVolume)
{
    if (shape.size() != 3 || sourceChunkShape.size() != 3) {
        throw std::runtime_error("planNormalGridSampledChunks expects 3D ZYX shape/chunkShape");
    }

    const size_t sliceAxis = normalGridSliceAxis(direction);
    const size_t numSlices = shape[sliceAxis];
    const size_t chunkDepth = sourceChunkShape[sliceAxis];
    if (chunkDepth == 0) {
        throw std::runtime_error("source chunk depth must be > 0");
    }

    const size_t sampleStep = static_cast<size_t>(std::max(1, sparseVolume));
    const size_t numSourceChunks = (numSlices + chunkDepth - 1) / chunkDepth;

    std::vector<NormalGridSampledChunkPlan> plans;
    plans.reserve(numSourceChunks);

    for (size_t sourceChunkIndex = 0; sourceChunkIndex < numSourceChunks; ++sourceChunkIndex) {
        const size_t sourceSliceBegin = sourceChunkIndex * chunkDepth;
        const size_t sourceSliceEnd = std::min(numSlices, sourceSliceBegin + chunkDepth);

        NormalGridSampledChunkPlan plan;
        plan.sourceChunkIndex = sourceChunkIndex;
        plan.sourceSliceBegin = sourceSliceBegin;
        plan.sourceSliceCount = sourceSliceEnd - sourceSliceBegin;

        for (size_t sliceIndex = sourceSliceBegin; sliceIndex < sourceSliceEnd; ++sliceIndex) {
            if ((sliceIndex % sampleStep) != 0) {
                continue;
            }
            plan.sampledSlices.push_back(
                NormalGridSampledSlice{sliceIndex, sliceIndex - sourceSliceBegin});
        }

        if (!plan.sampledSlices.empty()) {
            plans.push_back(std::move(plan));
        }
    }

    return plans;
}

// One chunk layer along the slice axis, decoded once and kept as one bit per
// voxel (voxel >= threshold). Holding bits instead of full slices lets a memory
// budget cover many more slices, so a chunk is rarely decoded twice.
class BinaryChunkLayer {
public:
    // Reads the layer for `localSlices` (indices within the chunk). When the
    // occupied chunks need more than `maxBytes`, the last slices are dropped:
    // sliceCount() leading slices are held (at least one), and the caller reads
    // the rest in another pass. Absent chunks are background.
    // `ioThreads` overrides the OMP team size, 0 keeps the default; read syscalls
    // block, so more threads than cores can help when IO-bound.
    BinaryChunkLayer(
        vcr::zarr::OpenedArray& source,
        NormalGridSliceDirection direction,
        size_t layerIndex,
        std::span<const int> localSlices,
        size_t maxBytes,
        int ioThreads = 0,
        uint8_t threshold = 1)
        : sliceCount_(localSlices.size())
    {
        if (threshold == 0) {
            throw std::runtime_error("BinaryChunkLayer: threshold must be >= 1");
        }
        if (source.meta.dtype != "|u1") {
            throw std::runtime_error("BinaryChunkLayer supports uint8 volumes only");
        }
        if (source.meta.fill != std::vector<std::uint8_t>{0}) {
            throw std::runtime_error(
                "input volume has non-zero zarr fill_value (" +
                source.meta.raw.value("fill_value", vcr::zarr::Json{}).dump() +
                "); vc_gen_normalgrids requires fill_value=0 so that missing or "
                "all-fill chunks can be treated as background. Re-export the "
                "volume with fill_value=0 and retry.");
        }

        const size_t sliceAxis = normalGridSliceAxis(direction);
        const size_t rowAxis = sliceAxis == 0 ? 1 : 0;
        const size_t colAxis = sliceAxis == 2 ? 1 : 2;
        const auto extent = [&](size_t axis) { return static_cast<size_t>(source.meta.shape[axis]); };
        const auto chunk = [&](size_t axis) { return static_cast<size_t>(source.meta.chunks[axis]); };
        const size_t sliceBegin = layerIndex * chunk(sliceAxis);
        for (int local : localSlices) {
            if (local < 0 || static_cast<size_t>(local) >= chunk(sliceAxis) ||
                sliceBegin + static_cast<size_t>(local) >= extent(sliceAxis)) {
                throw std::runtime_error("BinaryChunkLayer: local slice out of range");
            }
        }
        size_ = cv::Size(static_cast<int>(extent(colAxis)), static_cast<int>(extent(rowAxis)));
        const int chunkRows = static_cast<int>((extent(rowAxis) + chunk(rowAxis) - 1) / chunk(rowAxis));
        const int chunkCols = static_cast<int>((extent(colAxis) + chunk(colAxis) - 1) / chunk(colAxis));
        const std::array<size_t, 3> stride = {chunk(1) * chunk(2), chunk(2), 1};
        const size_t chunkBytes = source.meta.chunkBytes();

        std::exception_ptr failure;
        std::mutex mutex;  // failure, blocks_, bytes_, sliceCount_
        const int teamSize = ioThreads > 0 ? ioThreads : omp_get_max_threads();
        #pragma omp parallel num_threads(teamSize)
        {
            std::vector<uint8_t> voxels;
            std::vector<uint8_t> columns;

            #pragma omp for collapse(2) schedule(dynamic)
            for (int row = 0; row < chunkRows; ++row) {
                for (int col = 0; col < chunkCols; ++col) {
                    try {
                        std::array<size_t, 3> key{};
                        key[sliceAxis] = layerIndex;
                        key[rowAxis] = static_cast<size_t>(row);
                        key[colAxis] = static_cast<size_t>(col);
                        voxels.resize(chunkBytes);
                        if (!source.array->read_chunk(
                                vcr::Index(key.begin(), key.end()), voxels.data(), voxels.size())) {
                            continue;
                        }
                        Block block;
                        const size_t y = static_cast<size_t>(row) * chunk(rowAxis);
                        const size_t x = static_cast<size_t>(col) * chunk(colAxis);
                        block.rect = cv::Rect(
                            static_cast<int>(x), static_cast<int>(y),
                            static_cast<int>(std::min(chunk(colAxis), extent(colAxis) - x)),
                            static_cast<int>(std::min(chunk(rowAxis), extent(rowAxis) - y)));
                        size_t wanted;
                        {
                            std::lock_guard lock(mutex);
                            wanted = sliceCount_;
                        }
                        pack(voxels.data(), stride[sliceAxis], stride[rowAxis], stride[colAxis],
                             localSlices.first(wanted), threshold, columns, block);
                        std::lock_guard lock(mutex);
                        if (!trim(block)) continue;
                        bytes_ += block.bits.size();
                        blocks_.push_back(std::move(block));
                        while (bytes_ > maxBytes && sliceCount_ > 1) {
                            sliceCount_ -= (sliceCount_ + 7) / 8;
                            std::erase_if(blocks_, [&](Block& held) { return !trim(held); });
                            bytes_ = 0;
                            for (const auto& held : blocks_) bytes_ += held.bits.size();
                        }
                    } catch (...) {
                        std::lock_guard lock(mutex);
                        if (!failure) failure = std::current_exception();
                    }
                }
            }
        }
        if (failure) std::rethrow_exception(failure);
    }

    size_t sliceCount() const { return sliceCount_; }
    size_t bytes() const { return bytes_; }

    // The part of a slice that holds surface, in whole chunks, plus a margin of
    // one background pixel where the slice goes on. The margin keeps distances
    // and traces inside the part equal to those of the full slice.
    cv::Rect occupied(size_t slice) const
    {
        cv::Rect part;
        for (const auto& block : blocks_) {
            if (block.occupied[slice]) part |= block.rect;
        }
        if (part.empty()) return {};
        return cv::Rect(part.x - 1, part.y - 1, part.width + 2, part.height + 2) &
               cv::Rect(0, 0, size_.width, size_.height);
    }

    // Writes `part` of a slice as contiguous rows: 255 surface, 0 background.
    // `part` must contain occupied(slice).
    void draw(size_t slice, const cv::Rect& part, std::vector<uint8_t>& image) const
    {
        static const auto expand = [] {
            std::array<std::array<uint8_t, 8>, 256> table{};
            for (size_t value = 0; value < 256; ++value)
                for (size_t bit = 0; bit < 8; ++bit)
                    table[value][bit] = (value >> bit & 1) ? 255 : 0;
            return table;
        }();
        const size_t width = static_cast<size_t>(part.width);
        image.assign(width * static_cast<size_t>(part.height), 0);
        for (const auto& block : blocks_) {
            if (!block.occupied[slice]) continue;
            const size_t rows = static_cast<size_t>(block.rect.height);
            const size_t cols = static_cast<size_t>(block.rect.width);
            const size_t rowBytes = (cols + 7) / 8;
            const uint8_t* bits = block.bits.data() + slice * rows * rowBytes;
            for (size_t r = 0; r < rows; ++r, bits += rowBytes) {
                uint8_t* out = image.data() + (static_cast<size_t>(block.rect.y - part.y) + r) * width +
                               static_cast<size_t>(block.rect.x - part.x);
                for (size_t c = 0; c < cols; c += 8) {
                    std::copy_n(expand[bits[c / 8]].data(), std::min<size_t>(8, cols - c), out + c);
                }
            }
        }
    }

private:
    struct Block {
        cv::Rect rect;                  // pixels of the slice this chunk covers
        std::vector<uint8_t> bits;      // slice, row, column bits; rows start on a byte
        std::vector<uint8_t> occupied;  // per slice: any bit set
    };

    // Drops slices beyond sliceCount_; false when no surface is left.
    bool trim(Block& block) const
    {
        if (block.occupied.size() > sliceCount_) {
            block.bits.resize(block.bits.size() / block.occupied.size() * sliceCount_);
            block.bits.shrink_to_fit();
            block.occupied.resize(sliceCount_);
        }
        return std::ranges::count(block.occupied, 0) < std::ssize(block.occupied);
    }

    static void pack(
        const uint8_t* voxels, size_t sliceStride, size_t rowStride, size_t colStride,
        std::span<const int> slices, uint8_t threshold,
        std::vector<uint8_t>& columns, Block& block)
    {
        const size_t rows = static_cast<size_t>(block.rect.height);
        const size_t cols = static_cast<size_t>(block.rect.width);
        const size_t rowBytes = (cols + 7) / 8;
        const size_t sliceBytes = rows * rowBytes;
        block.bits.assign(slices.size() * sliceBytes, 0);
        block.occupied.assign(slices.size(), 0);
        if (colStride == 1) {
            for (size_t s = 0; s < slices.size(); ++s) {
                for (size_t r = 0; r < rows; ++r) {
                    const uint8_t* in = voxels + static_cast<size_t>(slices[s]) * sliceStride + r * rowStride;
                    uint8_t* out = block.bits.data() + s * sliceBytes + r * rowBytes;
                    // Whole bytes apart from the rest: a fixed inner count is faster.
                    for (size_t byte = 0; byte < cols / 8; ++byte) {
                        uint8_t value = 0;
                        for (size_t bit = 0; bit < 8; ++bit)
                            value |= static_cast<uint8_t>((in[byte * 8 + bit] >= threshold) << bit);
                        out[byte] = value;
                    }
                    for (size_t c = cols / 8 * 8; c < cols; ++c)
                        out[c / 8] |= static_cast<uint8_t>((in[c] >= threshold) << (c % 8));
                }
            }
        } else {
            // YZ: slices are neighbours in memory, so gather one byte of every
            // slice at a time instead of striding through the chunk per slice.
            const size_t depth = colStride;
            for (size_t r = 0; r < rows; ++r) {
                for (size_t byte = 0; byte < rowBytes; ++byte) {
                    columns.assign(depth, 0);
                    for (size_t bit = 0; bit < std::min<size_t>(8, cols - byte * 8); ++bit) {
                        const uint8_t* in = voxels + r * rowStride + (byte * 8 + bit) * colStride;
                        for (size_t d = 0; d < depth; ++d)
                            columns[d] |= static_cast<uint8_t>((in[d] >= threshold) << bit);
                    }
                    for (size_t s = 0; s < slices.size(); ++s)
                        block.bits[s * sliceBytes + r * rowBytes + byte] = columns[static_cast<size_t>(slices[s])];
                }
            }
        }
        for (size_t s = 0; s < slices.size(); ++s) {
            const auto slice = std::span(block.bits).subspan(s * sliceBytes, sliceBytes);
            block.occupied[s] = std::ranges::any_of(slice, [](uint8_t value) { return value != 0; });
        }
    }

    cv::Size size_;
    std::vector<Block> blocks_;
    size_t sliceCount_ = 0;
    size_t bytes_ = 0;
};

}  // namespace vc::core::util
