#pragma once

#include <string_view>

#include "args.hpp"
#include "common.hpp"

namespace ow::cli {

/// A subcommand of the otolithworks program.
struct Command {
    std::string_view name;
    std::string_view summary;
    std::string_view usage;
    /// What the command prints and what each option does, shown by --help.
    std::string_view details;
    int (*run)(Args&, Streams&);
};

int alk_command(Args& args, Streams& io);
int backcalc_command(Args& args, Streams& io);
int catchcurve_command(Args& args, Streams& io);
int check_command(Args& args, Streams& io);
int consistency_command(Args& args, Streams& io);
int cpue_command(Args& args, Streams& io);
int depletion_command(Args& args, Streams& io);
int forecast_command(Args& args, Streams& io);
int growth_command(Args& args, Streams& io);
int lbi_command(Args& args, Streams& io);
int lengths_command(Args& args, Streams& io);
int lw_command(Args& args, Streams& io);
int mark_command(Args& args, Streams& io);
int maturity_command(Args& args, Streams& io);
int mortality_command(Args& args, Streams& io);
int msy_command(Args& args, Streams& io);
int precision_command(Args& args, Streams& io);
int production_command(Args& args, Streams& io);
int project_command(Args& args, Streams& io);
int simulate_command(Args& args, Streams& io);
int sr_command(Args& args, Streams& io);
int status_command(Args& args, Streams& io);
int survey_command(Args& args, Streams& io);
int vpa_command(Args& args, Streams& io);
int ypr_command(Args& args, Streams& io);

}  // namespace ow::cli
