#include "file_formats.hpp"

namespace ow::cli {

namespace {

constexpr std::string_view text =
    "Files otolithworks reads\n"
    "\n"
    "Sheets are comma separated with a header row. Column names are matched without regard to\n"
    "case, and spaces, hyphens and underscores are alike, so Total Length and total_length are\n"
    "one column. Blank lines and lines starting # are skipped, and a file name of - reads\n"
    "standard input.\n"
    "\n"
    "stock file (.ini), for ypr, msy, vpa, project, simulate, lbi and mortality\n"
    "  [stock]          name, first age, last age, plus group (yes or no), fbar from, fbar to,\n"
    "                   spawning (the share of the year before spawning), length unit (cm, mm\n"
    "                   or in), weight unit (g, kg, t or lb), numbers (fish, thousands or\n"
    "                   millions)\n"
    "  [growth]         model (von bertalanffy, gompertz or logistic), linf, k, t0\n"
    "  [length weight]  a, b, for W = a L^b in the stock's units\n"
    "  [maturity]       l50 and l95, or a50 and a95, or a and b on the logit scale\n"
    "  [selectivity]    as maturity\n"
    "  [mortality]      m, or max age to take M from Then et al.\n"
    "  [recruitment]    model (beverton-holt, ricker or hockey-stick) with a and b, or\n"
    "                   steepness and r0 for Beverton-Holt; sigma of log recruitment and\n"
    "                   rho, the lag one autocorrelation of its deviations\n"
    "  [at age]         catch weight, stock weight, maturity, selectivity, m: one value an\n"
    "                   age, in place of what the curves give\n"
    "\n"
    "aged fish, for growth, lw, maturity and alk\n"
    "  age, length, and as the command needs them weight and mature (1 or 0, yes or no,\n"
    "  M or I)\n"
    "\n"
    "length sample, for lengths, alk and lbi\n"
    "  length, and number when a row stands for more than one fish\n"
    "\n"
    "age readings, for precision\n"
    "  reader_1, reader_2 ...: one column of ages for each reader, one row an otolith\n"
    "\n"
    "otolith radii, for backcalc\n"
    "  length, radius, annulus_1, annulus_2 ... (or r1, r2 ...) from the core outward\n"
    "\n"
    "catch at age and indices, for catchcurve, vpa and simulate\n"
    "  catchcurve: age, catch\n"
    "  vpa: year, then a column for each age named by the age, the last 10+ for a plus\n"
    "  group; indices have the same form over the years and ages they cover\n"
    "\n"
    "stock and recruitment, for sr\n"
    "  year, ssb, recruits\n"
    "\n"
    "catch and index, for production\n"
    "  year, catch, index (or cpue); years without an index left blank\n"
    "\n"
    "logbook, for cpue\n"
    "  year, catch, effort, and the factor columns named by --factors\n"
    "\n"
    "survey, for survey\n"
    "  tows: stratum, catch, and swept when the swept area was measured\n"
    "  strata: stratum, area\n"
    "\n"
    "marking and depletion, for mark and depletion\n"
    "  census: caught, recaptured, newly_marked, one row a sample\n"
    "  depletion: catch and effort, one row a period, or catch alone for removal passes\n"
    "\n"
    "numbers at age, for project\n"
    "  age, number; the last age may be written 10+\n";

}  // namespace

std::string_view file_formats() {
    return text;
}

}  // namespace ow::cli
