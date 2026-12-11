#pragma once
#include "continuity/checkpoint.hpp"
#include "thermal/local/continue.hpp"
#include <filesystem>
#include <string>

namespace thermal {
std::string make_local_report(const Config& config, const Run& checkpoint,
    const LocalResult& result);
void save_local_report(const std::filesystem::path& path, const Config& config,
    const Run& checkpoint, const LocalResult& result);
void verify_local_report(const std::filesystem::path& report_path, const Config& config,
    const std::filesystem::path& checkpoint_path);
}
