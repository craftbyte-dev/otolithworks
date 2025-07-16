#include "otolithworks/cli.hpp"

#include <array>
#include <format>

#include "args.hpp"
#include "commands.hpp"
#include "file_formats.hpp"
#include "otolithworks/error.hpp"
#include "otolithworks/version.hpp"

namespace ow::cli {

namespace {

constexpr std::array<Command, 25> commands{{
    {"alk", "age a length sample with an age-length key",
     "otolithworks alk [--width W] [--start S] [--fill] [--key] [--number COL] AGED LENGTHS",
     "Builds an age-length key from the fish in AGED, which have a length and an age, and\n"
     "uses it to age the length sample in LENGTHS: one fish a row, or numbers at length when\n"
     "the sheet has a number or count column. Prints the numbers and proportion at each age\n"
     "with standard errors for the two stages of sampling, and the length classes the key\n"
     "could not age.\n\n"
     "  --width W      the width of the length classes; 1\n"
     "  --start S      where the classes start; 0\n"
     "  --fill         age fish in classes without aged fish by the nearest class that has some\n"
     "  --key          print the key itself, the share of each age in each class\n"
     "  --number COL   the column of numbers at length in LENGTHS\n"
     "  --csv          write the age composition as comma separated values\n",
     alk_command},
    {"backcalc", "back-calculate length at each annulus",
     "otolithworks backcalc [--method NAME] [--hatch-length L --hatch-radius R] SHEET",
     "Reads each fish's length at capture, its otolith radius and the radius to each annulus\n"
     "(columns annulus_1, annulus_2 ... or r1, r2 ...), fits the body to otolith relation of\n"
     "the sample, and prints the mean back-calculated length at each annulus for the fish of\n"
     "each age at capture, noting Lee's phenomenon where the first annulus falls with age.\n\n"
     "  --method NAME     fraser-lee (the default), dahl-lea, sph, bph or bi\n"
     "  --hatch-length L  the length at hatching, for the biological intercept\n"
     "  --hatch-radius R  the otolith radius at hatching, for the biological intercept\n",
     backcalc_command},
    {"catchcurve", "estimate total mortality from catch at age",
     "otolithworks catchcurve [--first AGE] [--last AGE] [--m M] [--level P] SHEET",
     "Fits the descending limb of a catch at age, from the age with the largest catch to the\n"
     "oldest age caught unless told otherwise, by regression of log catch on age, by the same\n"
     "regression weighted toward the well sampled ages, and by Chapman and Robson's estimator\n"
     "with Smith et al.'s bias correction and its error inflated for overdispersion.\n\n"
     "  --first AGE   the first age of the limb; the peak by default\n"
     "  --last AGE    the last age of the limb; the oldest with a catch by default\n"
     "  --m M         natural mortality, to print F = Z - M\n"
     "  --level P     the confidence level of the limits; 0.95\n",
     catchcurve_command},
    {"check", "look over a stock file before using it", "otolithworks check STOCK",
     "Reads a stock file and prints the schedule it gives at age with M/K, Lopt, longevity,\n"
     "the unfished stock per recruit and, with a recruitment relation, the unfished stock\n"
     "itself. Warns about settings nothing reads, an M/K outside what fish usually show, M far\n"
     "from what the maximum age suggests, maturity beyond Linf, fish caught before they\n"
     "mature and a relation that cannot sustain the stock. Exits with 3 when it warns.\n",
     check_command},
    {"consistency", "see how well a survey follows its cohorts", "otolithworks consistency INDEX",
     "Correlates the log index of each cohort at one age with the same cohort a year older,\n"
     "for each pair of ages below the plus group, and judges the survey by the mean\n"
     "correlation. A survey that cannot follow its cohorts should carry less weight in a\n"
     "tuned assessment.\n",
     consistency_command},
    {"cpue", "standardise a catch rate index from logbooks",
     "otolithworks cpue [--factors COL,COL...] [--delta] SHEET",
     "Fits log(catch / effort) to year and the factors named, such as vessel, month and area,\n"
     "and prints the nominal and standardised indices by year, each scaled to a mean of one,\n"
     "with the CV of the standardised index and the effect of each factor level. A change in\n"
     "the fleet's make up that the raw catch rate hides shows as a gap between the two.\n\n"
     "  --factors COL,COL   the columns to standardise for\n"
     "  --delta             multiply in the chance of a catch in each year, so the records\n"
     "                      that caught nothing count (the delta-lognormal index)\n"
     "  --csv               write the index by year as comma separated values\n"
     "  --json              write the index and the factor effects as JSON\n",
     cpue_command},
    {"depletion", "estimate a population fished down",
     "otolithworks depletion [--removal] [--level P] SHEET",
     "Estimates the size of a closed population from the catches of successive periods of\n"
     "fishing: by Leslie's and DeLury's methods from a sheet of catch and effort, or with\n"
     "--removal by Zippin's maximum likelihood from passes of equal effort, as an\n"
     "electrofishing survey of a stream reach takes them.\n\n"
     "  --removal   treat the rows as removal passes; no effort column is needed\n"
     "  --level P   the confidence level of the interval; 0.95\n",
     depletion_command},
    {"forecast", "tabulate catch options for the advice year",
     "otolithworks forecast --stock STOCK (--index FILE[@T] ... | --terminal-f F) [--recent N] "
     "CATCH",
     "Runs the VPA, carries its survivors into the intermediate year at status quo F, the mean\n"
     "of the recent years' F-bar with their F at age, and tabulates the catch and the spawning\n"
     "stock that follow in the advice year from F at multiples of status quo, F0.1 and, with the\n"
     "stock file's recruitment, Fmsy. Recruitment is the geometric mean of the analysis's,\n"
     "leaving out the last two years.\n\n"
     "  --recent N   the years status quo F and selectivity are averaged over; 3\n"
     "  --json       write the intermediate year and the options as JSON\n",
     forecast_command},
    {"growth", "fit a growth curve to aged fish",
     "otolithworks growth [--model NAME|all] [--age COL] [--length COL] [--level P] "
     "[--bootstrap N [--seed S]] SHEET",
     "Fits a growth curve to the length and age of each fish by least squares and prints its\n"
     "parameters with standard errors and confidence limits, the residual spread, and the\n"
     "mean length at each age beside the curve at the mean age of those fish.\n\n"
     "  --model NAME   von bertalanffy (the default), gompertz or logistic; all fits the\n"
     "                 three and compares them by AIC\n"
     "  --age COL      the column of ages; age, ring_count or annuli by default\n"
     "  --length COL   the column of lengths; length, length_cm or tl by default\n"
     "  --level P      the confidence level of the limits; 0.95\n"
     "  --bootstrap N  also refit N resamples of the fish for percentile limits\n"
     "  --seed S       the seed of the resampling, so a run can be repeated; 1\n"
     "  --json         write the fit and the mean lengths at age as JSON\n"
     "  --by COL       fit each of two groups in a column, such as sex, and compare them by\n"
     "                 Kimura's likelihood ratio tests\n",
     growth_command},
    {"lbi", "judge a fishery from the lengths in its catch",
     "otolithworks lbi (--stock FILE | --linf L --k K --m M --lmat L) [--lc L] [--width W] "
     "SHEET",
     "Prints Froese's indicators of a catch's length composition, the shares of mature fish,\n"
     "of fish near the optimum length and of large old fish, with Lopt from Linf and M/K, then\n"
     "estimates Z from the mean length of the fish fully selected and from Pauly's\n"
     "length-converted catch curve, and Linf and Z/K from the Powell-Wetherall plot. No ages\n"
     "are needed.\n\n"
     "  --stock FILE    take Linf, K, M and L50 from a stock file\n"
     "  --linf L --k K  von Bertalanffy growth\n"
     "  --m M           natural mortality\n"
     "  --lmat L        the length at 50% maturity\n"
     "  --lc L          the length of full selection; the peak of the catch by default\n"
     "  --width W       the width of the length classes; 1\n",
     lbi_command},
    {"lengths", "summarise a length sample",
     "otolithworks lengths [--width W] [--start S] [--number COL] [--mls L] [--smooth N] "
     "SHEET",
     "Tallies a length sample into classes and prints the frequency with its cumulative\n"
     "share, the mean, spread and quantiles, the modes that mark each cohort, and the share\n"
     "of fish above a minimum landing size.\n\n"
     "  --width W      the width of the length classes; 1\n"
     "  --start S      where the classes start; 0\n"
     "  --number COL   a column of numbers at length, when each row is not one fish\n"
     "  --mls L        a minimum landing size to report the share above\n"
     "  --smooth N     the classes of the running mean the modes are found on; 3\n"
     "  --csv          write the frequency as comma separated values\n",
     lengths_command},
    {"lw", "fit a length weight relationship",
     "otolithworks lw [--length COL] [--weight COL] [--outliers SD] [--level P] SHEET",
     "Fits W = a L^b on logarithms to every fish with both a length and a weight, prints the\n"
     "exponent with its confidence limits and the bias correction for predicting mean weights,\n"
     "tests the exponent against 3, and lists the fish far enough from the fit to be\n"
     "mistakes, with the sheet line each came from.\n\n"
     "  --length COL     the column of lengths; length, length_cm or tl by default\n"
     "  --weight COL     the column of weights; weight, weight_g or wt by default\n"
     "  --outliers SD    how many standard errors from the fit make a fish suspect; 3\n"
     "  --by COL         fit each group in a column, such as month or sex, and test whether\n"
     "                   their exponents and then their levels differ\n"
     "  --level P        the confidence level of the limits; 0.95\n",
     lw_command},
    {"mark", "estimate a population by mark and recapture",
     "otolithworks mark (--marked M --caught C --recaptured R | CENSUS) [--level P]",
     "From the three counts of a two sample experiment, prints Chapman's and Bailey's forms of\n"
     "the Petersen estimate with intervals from the Poisson distribution of the recaptures, or\n"
     "a normal one once there are 50. From a census sheet of samples (caught, recaptured,\n"
     "newly_marked) prints Schnabel's and Schumacher and Eschmeyer's estimates.\n\n"
     "  --marked M       fish marked and released\n"
     "  --caught C       fish caught in the second sample\n"
     "  --recaptured R   marked fish among them\n"
     "  --plan N         plan a study of about N fish instead: the second sample each number\n"
     "                   of marks needs\n"
     "  --accuracy A     the share of N the plan's estimate should fall within; 0.25\n"
     "  --level P        the confidence level of the interval; 0.95\n",
     mark_command},
    {"maturity", "fit a maturity ogive", "otolithworks maturity [--age] [--level P] SHEET",
     "Fits a logistic maturity ogive by binomial regression to fish recorded one a row as\n"
     "mature or not (1 or 0, yes or no, M or I), or to rows of mature fish out of a total at\n"
     "each length when the sheet has a total column, and prints L50 with its\n"
     "confidence limits, L25, L75 and L95.\n\n"
     "  --age       fit against age instead of length\n"
     "  --level P   the confidence level of the limits on L50; 0.95\n",
     maturity_command},
    {"mortality", "estimate natural mortality from life history",
     "otolithworks mortality [--stock FILE] [--max-age T] [--linf L --k K] [--temperature C] "
     "[--maturity-age A]",
     "Prints every empirical estimate of M that the life history allows, Then et al.'s\n"
     "recommended maximum age and growth estimators first, with their median.\n\n"
     "  --stock FILE        take Linf, K and the maximum age from a stock file\n"
     "  --max-age T         the oldest age seen, in years\n"
     "  --linf L --k K      von Bertalanffy Linf in centimetres and K a year\n"
     "  --temperature C     the mean water temperature, for Pauly's estimator\n"
     "  --maturity-age A    the age at 50% maturity, for Rikhter and Efanov's\n",
     mortality_command},
    {"msy", "find MSY and its reference points", "otolithworks msy [--fcap F] STOCK",
     "Combines the stock file's per recruit biology with its [recruitment] relation into\n"
     "equilibrium recruitment, spawning stock and yield at each F, and prints Fmsy, MSY,\n"
     "Bmsy, the unfished stock B0, Fcrash and a table of the equilibrium around Fmsy.\n\n"
     "  --fcap F   the highest F searched; 3\n"
     "  --json     write the reference points as JSON\n",
     msy_command},
    {"precision", "compare the ages two or more readers gave",
     "otolithworks precision [--readers COL,COL...] SHEET",
     "Compares the ages each reader gave the same otoliths: the share they agree on exactly\n"
     "and to within a year, the average percent error and coefficient of variation, the age\n"
     "bias table of the second reader against the first, and Bowker's and Evans and Hoenig's\n"
     "tests of symmetry. Otoliths a reader left blank are left out.\n\n"
     "  --readers COL,COL   the reader columns; those starting with reader by default\n"
     "  --by-age            also print agreement and CV for the otoliths of each mean age\n"
     "  --error-matrix      also print how often the second reader reads each age of the\n"
     "                      first, taken as the reference, as each age\n",
     precision_command},
    {"production", "fit a surplus production model to catch and an index",
     "otolithworks production [--model NAME] [--shape P] [--depletion D|free] SHEET",
     "Fits a biomass dynamic model to a catch series and an index of abundance (a survey or a\n"
     "standardised catch rate; years without one may be left blank) and prints r, K, MSY and\n"
     "the reference points, with biomass and exploitation against Bmsy and Fmsy by year and\n"
     "the yield that would hold next year's biomass steady.\n\n"
     "  --model NAME        schaefer (the default), fox or pella-tomlinson\n"
     "  --shape P           the pella-tomlinson shape; 1 is the Schaefer curve\n"
     "  --depletion D       the first year's biomass as a share of K; 1 by default, or free\n"
     "                      to estimate it\n"
     "  --json              write the fit, the series and the status as JSON\n"
     "  --project N         project the biomass N years ahead from the fit\n"
     "  --catch C           the catch of each projected year; the last year's by default\n",
     production_command},
    {"project", "project the stock under a harvest control rule",
     "otolithworks project --stock STOCK (--numbers FILE | --from-f F) --rule NAME [OPTIONS]",
     "Projects the stock a year at a time from numbers at age (a sheet of age and number, such\n"
     "as the last year of a VPA) or from the equilibrium of an F, fishing by the rule given and\n"
     "recruiting from the stock file's relation. With more than one run, recruitment varies by\n"
     "the stock file's sigma and the table gives percentiles and the risk of falling below\n"
     "Blim each year.\n\n"
     "  --rule NAME       constant-f, constant-catch, ices or 40-10\n"
     "  --f F             the rule's target F\n"
     "  --catch T         the constant catch in tonnes\n"
     "  --btrigger T      the ICES rule's trigger in tonnes of SSB\n"
     "  --blim T          the limit to measure risk against, in tonnes of SSB\n"
     "  --max-change P    the largest change in catch from a year to the next, as a share\n"
     "  --years N         how far to project; 10\n"
     "  --replicates N    runs with recruitment drawn afresh; 1\n"
     "  --seed S          the seed of those draws; 1\n"
     "  --start-year Y    the year the projection starts; 1\n",
     project_command},
    {"simulate", "simulate a fished stock and its data",
     "otolithworks simulate --stock STOCK --out DIR (--f LIST | --f-start F --f-end F --years N) "
     "[OPTIONS]",
     "Runs the stock forward as an operating model, fished at the F given for each year with\n"
     "recruitment from the stock file's relation and sigma, and writes the data its sampling\n"
     "would give: the catch at age from a market sample, a survey index at age with lognormal\n"
     "error, a sample of aged fish from the final year's catch with lengths, weights and\n"
     "maturity, and the truth those came from. Running an assessment on the files shows how\n"
     "close it gets.\n\n"
     "  --f LIST          F at full selection in each year, separated by commas\n"
     "  --f-start F       the first year's F, rising or falling in a line to --f-end\n"
     "  --years N         how many years, with --f-start and --f-end\n"
     "  --first-year Y    the first year; 2000\n"
     "  --survey-cv CV    the survey's error; 0.25\n"
     "  --survey-q Q      the survey's catchability; 0.001\n"
     "  --sample N        fish measured from each year's catch; 1000\n"
     "  --aged N          fish aged in the final year; 400\n"
     "  --seed S          the seed, so a run can be repeated; 1\n",
     simulate_command},
    {"sr", "fit stock-recruitment relations", "otolithworks sr [--model NAME|all] SHEET",
     "Fits Beverton-Holt, Ricker and hockey stick relations with lognormal errors to the\n"
     "spawning stock and recruitment of each year, compares them by AIC, and prints the log\n"
     "residuals of the best with their spread and lag one autocorrelation.\n\n"
     "  --model NAME   beverton-holt, ricker or hockey-stick; all by default\n",
     sr_command},
    {"status", "judge the stock against its reference points",
     "otolithworks status --stock STOCK (--index FILE[@T] ... | --terminal-f F) [--blim T | "
     "--blim-from NAME] [--sigma-b S] [--sigma-f S] CATCH",
     "Runs the VPA as vpa does, takes Blim from the hockey stick break point of its stock and\n"
     "recruitment pairs (or the lowest SSB, or a value given), works out Bpa, Flim, Fpa and\n"
     "Fmsy with the stock file's recruitment or one fitted to the pairs, and says where the\n"
     "final year's SSB and F stand against them and what the advice rule would set F at.\n\n"
     "  --blim T          Blim in tonnes of SSB\n"
     "  --blim-from NAME  hockey-stick (the default) or bloss\n"
     "  --sigma-b S       the uncertainty of SSB behind Bpa; 0.2\n"
     "  --sigma-f S       the uncertainty of F behind Fpa; 0.2\n"
     "  --json            write the reference points and the status as JSON\n",
     status_command},
    {"survey", "estimate abundance from a stratified random survey",
     "otolithworks survey --strata FILE [--q Q] [--allocate N] [--level P] TOWS",
     "Works out the stratified mean catch per tow, or density where the sheet has each tow's\n"
     "swept area, with its standard error and an interval on Satterthwaite's effective degrees\n"
     "of freedom, and the swept area total over the survey. With --allocate, shares a number\n"
     "of tows among the strata by area and by Neyman's rule for the next survey.\n\n"
     "  --strata FILE   a sheet of stratum names and their areas\n"
     "  --q Q           the gear's catchability for the swept area total; 1\n"
     "  --delta         estimate each stratum by Pennington's delta distribution, for\n"
     "                  catches that are often zero and lognormal when not\n"
     "  --allocate N    share N tows among the strata\n"
     "  --level P       the confidence level of the interval; 0.95\n"
     "  --csv           write each stratum and the whole survey as comma separated values; the\n"
     "                  whole survey's variance is that of its stratified mean\n"
     "  --json          write the estimate and its strata as JSON\n",
     survey_command},
    {"vpa", "reconstruct the stock from its catch at age",
     "otolithworks vpa --stock STOCK (--terminal-f F | --index FILE[@TIMING] ...) [OPTIONS] "
     "CATCH",
     "Runs a virtual population analysis back through the catch at age in CATCH, a sheet of\n"
     "year by age. With one or more indices of abundance at age it chooses the final year's F\n"
     "so the analysis agrees with them; with --terminal-f alone it takes that F at full\n"
     "selection and the stock file's selectivity. M, stock weights and maturity come from the\n"
     "stock file unless given as matrices of their own. Prints recruitment, spawning stock,\n"
     "F-bar over the stock file's ages and the catch by year.\n\n"
     "  --stock FILE         the stock file, for ages, M, weights, maturity and F-bar ages\n"
     "  --index FILE@T       an index at age taken a share T through the year; 0.5 by default\n"
     "  --terminal-f F       the final year's F at full selection, without tuning\n"
     "  --m FILE             M by year and age\n"
     "  --weights FILE       stock weights by year and age\n"
     "  --maturity FILE      maturity by year and age\n"
     "  --pope               use Pope's approximation\n"
     "  --shrink SE          shrink the final year's F toward its mean of the five years\n"
     "                       before, counted as an estimate with this log standard error\n"
     "  --landings FILE      reported landings by year in tonnes, for a sum of products check\n"
     "  --sop-correct        scale each year's catch at age to the landings reported\n"
     "  --matrices           also print the numbers and F at age\n"
     "  --retro N            run a retrospective of N peels and print Mohn's rho\n"
     "  --json               write the series by year and the tuning as JSON\n"
     "  --csv                write the table by year as comma separated values\n",
     vpa_command},
    {"ypr", "work out yield and spawning stock per recruit",
     "otolithworks ypr [--fmax F] [--step S] [--schedule] STOCK",
     "Works out yield, catch numbers and spawning stock biomass per recruit over a range of\n"
     "F from the stock file's biology, then the reference points Fmax, F0.1 and the F that\n"
     "leaves 40, 35, 30 and 20 percent of the unfished spawning stock per recruit.\n\n"
     "  --fmax F      the highest F of the table; 2\n"
     "  --step S      the step between rows; 0.1\n"
     "  --schedule    also print the weights, maturity, selectivity and M at age\n"
     "  --isopleth    print yield per recruit over F and the length at first capture instead,\n"
     "                keeping the selectivity's spread, to compare meshes\n"
     "  --json        write the curve and the reference points as JSON\n"
     "  --csv         write the per recruit table as comma separated values\n",
     ypr_command},
}};

void print_usage(std::ostream& out) {
    out << "usage: otolithworks COMMAND [OPTIONS] FILE\n\ncommands:\n";
    for (const auto& c : commands) {
        out << std::format("  {:<12}{}\n", c.name, c.summary);
    }
    out << "\nRun 'otolithworks COMMAND --help' for the options of a command and\n"
           "'otolithworks help files' for the files it reads.\n";
}

}  // namespace

int run(const std::vector<std::string>& words, std::istream& in, std::ostream& out,
        std::ostream& err) {
    if (words.empty()) {
        print_usage(err);
        return 2;
    }
    const std::string& name = words[0];
    if (name == "help" || name == "--help" || name == "-h") {
        if (words.size() > 1 && words[1] == "files") {
            out << file_formats();
            return 0;
        }
        if (words.size() > 1) {
            for (const auto& c : commands) {
                if (c.name == words[1]) {
                    out << "usage: " << c.usage << "\n\n" << c.details;
                    return 0;
                }
            }
            err << "otolithworks: no help for '" << words[1] << "', which is not a command\n";
            print_usage(err);
            return 2;
        }
        print_usage(out);
        return 0;
    }
    if (name == "--version") {
        out << "otolithworks " << ow::version << '\n';
        return 0;
    }
    for (const auto& c : commands) {
        if (c.name != name) {
            continue;
        }
        Args args(std::vector<std::string>(words.begin() + 1, words.end()));
        Streams io{in, out};
        try {
            if (args.flag("help")) {
                out << "usage: " << c.usage << "\n\n" << c.details;
                return 0;
            }
            return c.run(args, io);
        } catch (const UsageError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << "\nusage: " << c.usage << '\n';
            return 2;
        } catch (const InputError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << '\n';
            return 1;
        } catch (const EstimateError& e) {
            err << "otolithworks " << c.name << ": " << e.what() << '\n';
            return 1;
        }
    }
    err << "otolithworks: unknown command '" << name << "'\n";
    print_usage(err);
    return 2;
}

}  // namespace ow::cli
