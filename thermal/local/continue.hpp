#pragma once
#include "continuity/checkpoint.hpp"
#include "thermal/local/hybrid.hpp"

namespace thermal {
struct LocalResult {
    RefineRegion region;
    std::size_t handoff = 0;     // completed stages in the coarse checkpoint
    std::size_t completed = 0;   // total completed stages (prefix + continued)
    std::size_t steps = 0;       // total accepted steps across the whole handoff run
    Field field;                 // hybrid field at the final time
    std::vector<StageEvidence> history;  // checkpoint prefix copied, then hybrid stages
    std::vector<double> handoff_sample;  // probe samples on the remapped handoff field
    std::size_t fine_cells = 0;
    std::size_t interface_links = 0;
    double remap_energy_start = 0;
    double coarse_energy_handoff = 0;
};

// Continue a valid coarse checkpoint through the remaining stages on the
// hybrid local-refinement mesh. The checkpoint's stage evidence (including all
// probe exposure accumulated before the handoff) is retained verbatim and the
// new stage ledgers use the same observation/integration conventions.
LocalResult continue_refined(const Config& config, const RefineRegion& region,
    const Run& checkpoint);

// Deterministic replay used by `refine-verify`.
LocalResult replay_refined(const Config& config, const RefineRegion& region,
    const Run& checkpoint);
}
