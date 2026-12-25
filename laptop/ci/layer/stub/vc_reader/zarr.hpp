#pragma once
// In-memory stand-in for the members NormalGridGenerate.hpp uses.
#include <cstring>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include <atomic>
#include <stdexcept>
#include <nlohmann/json.hpp>
namespace vcr { using Index = std::vector<std::size_t>; 
namespace zarr { using Json = nlohmann::json;
struct Array { std::map<Index,std::vector<uint8_t>> m; std::atomic<int> reads{0}; int throwAt=-1;
  bool read_chunk(const Index& i, uint8_t* out, size_t n){ int k=reads++; if(k==throwAt) throw std::runtime_error("read fail");
    auto it=m.find(i); if(it==m.end()){std::memset(out,0,n);return false;} std::memcpy(out,it->second.data(),n);return true;} };
struct Meta { std::vector<int64_t> shape, chunks; std::string dtype="|u1"; std::vector<uint8_t> fill{0}; Json raw; size_t chunkBytes() const {return size_t(chunks[0]*chunks[1]*chunks[2]);} };
struct OpenedArray { Meta meta; std::unique_ptr<Array> array=std::make_unique<Array>(); }; } }
