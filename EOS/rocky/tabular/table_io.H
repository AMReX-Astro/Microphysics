#ifndef ROCKY_TABLE_IO_H
#define ROCKY_TABLE_IO_H

#include "hybrid.H"
#include <rocky_physics_id.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Utility.H>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string_view>

namespace rocky::table_io {

// Versioned, little-endian binary64. Never serialize struct padding,
// pointers, enum representations or compiler-specific object layouts.
inline constexpr std::string_view magic = "ROCKY01\n";
inline constexpr std::size_t material_size =
    3*boundary_curve::count*2*8 + Hybrid::grid.nrho*Hybrid::grid.nT*(9*8+1);
inline constexpr std::size_t file_size = magic.size()+64+2*material_size+8;

inline void append(std::string& bytes, std::uint64_t word)
{
    for (int i = 0; i < 8; ++i) {
        bytes.push_back(static_cast<char>((word >> (8*i)) & 255));
    }
}

inline std::uint64_t take(std::string_view& bytes)
{
    std::uint64_t word = 0;
    for (int i = 0; i < 8; ++i) {
        word |= std::uint64_t(static_cast<unsigned char>(bytes[i])) << (8*i);
    }
    bytes.remove_prefix(8);
    return word;
}

// FNV-1a detects file damage independently of the SHA-256 source ID.
inline std::uint64_t checksum(std::string_view bytes)
{
    std::uint64_t result = 14695981039346656037ULL;
    for (unsigned char c : bytes) { result = (result ^ c)*1099511628211ULL; }
    return result;
}

template <typename Number, typename Flag>
void fields(Hybrid& model, Number number, Flag flag)
{
    for (auto* curve : {&model.sublimation, &model.vaporization, &model.melting}) {
        for (auto& pair : curve->values) {
            number(pair.low);
            number(pair.high);
        }
    }
    for (auto& node : model.nodes) {
        for (auto& row : node.d) {
            for (Real& value : row) { number(value); }
        }
        flag(node.usable);
    }
}

inline std::string generate()
{
    std::string bytes(magic);
    bytes.reserve(file_size);
    bytes += physics_id;
    for (auto id : {Material::forsterite, Material::Fe85Si15}) {
        Hybrid model(id);
        model.generate();
        fields(model, [&](Real v) { append(bytes, std::bit_cast<std::uint64_t>(v)); },
               [&](bool b) { bytes.push_back(static_cast<char>(b)); });
    }
    append(bytes, checksum(bytes));
    return bytes;
}

inline void decode(std::string_view bytes, Hybrid& mantle, Hybrid& core)
{
    if (bytes.size() != file_size || !bytes.starts_with(magic)) {
        throw std::runtime_error("wrong rocky table version or length");
    }
    if (bytes.substr(magic.size(),64) != physics_id) {
        throw std::runtime_error("stale rocky table: physics SHA-256 differs from the executable");
    }
    auto trailer = bytes.substr(bytes.size()-8);
    bytes.remove_suffix(8);
    if (checksum(bytes) != take(trailer)) { throw std::runtime_error("rocky table checksum mismatch"); }
    bytes.remove_prefix(magic.size()+64);
    for (auto* m : {&mantle, &core}) {
        fields(*m, [&](Real& v) {
            v = std::bit_cast<Real>(take(bytes));
            if (!std::isfinite(v)) { throw std::runtime_error("nonfinite rocky table value"); }
        }, [&](bool& flag) {
            if (bytes.front() != 0 && bytes.front() != 1) { throw std::runtime_error("bad rocky cell mask"); }
            flag = bytes.front() != 0;
            bytes.remove_prefix(1);
        });
    }
}

inline void publish(const std::filesystem::path& path)
{
    const auto bytes = generate();
    const auto tmp = path.string()+"."+amrex::UniqueString()+".tmp";
    try {
        std::ofstream stream;
        stream.exceptions(std::ios::failbit | std::ios::badbit);
        stream.open(tmp, std::ios::binary);
        stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        stream.close();
        // Publish the complete file without replacing a concurrent writer.
        std::error_code error;
        std::filesystem::create_hard_link(tmp, path, error);
        if (error && error != std::errc::file_exists) {
            throw std::filesystem::filesystem_error("cannot publish rocky table", path, error);
        }
    } catch (...) {
        std::error_code ignored;
        std::filesystem::remove(tmp, ignored);
        throw;
    }
    std::filesystem::remove(tmp);
}

inline void load(const std::string& path, Hybrid& mantle, Hybrid& core)
{
    namespace pd = amrex::ParallelDescriptor;
    try {
        if (pd::IOProcessor()) {
            if (!std::filesystem::exists(path)) { publish(path); }
            if (std::filesystem::file_size(path) != file_size) {
                throw std::runtime_error("wrong rocky table length");
            }
        }
        amrex::Vector<char> bytes;
        pd::ReadAndBcastFile(path,bytes);
        decode({bytes.data(),static_cast<std::size_t>(bytes.size()-1)},mantle,core);
    } catch (const std::exception& e) {
        amrex::Error("rocky: "+path+": "+e.what()+
                     ". Generate a fresh file with eos.rocky_table_file=<new path> or use eos.rocky_use_tables=0.");
    }
}

} // namespace rocky::table_io
#endif
