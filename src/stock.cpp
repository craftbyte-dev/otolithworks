#include "otolithworks/stock.hpp"

#include <cmath>

#include "otolithworks/error.hpp"
#include "otolithworks/growth.hpp"
#include "otolithworks/natural_mortality.hpp"
#include "otolithworks/text.hpp"

namespace ow {

namespace {

const Ini::Section& need_section(const Ini& ini, const char* name) {
    const auto* s = ini.section(name);
    if (!s) {
        throw InputError(std::string("the stock file has no [") + name + "] section");
    }
    return *s;
}

int whole(double v, const Ini::Section& s, const char* key) {
    if (v != std::floor(v)) {
        throw InputError("[" + s.name + "] " + key + " must be a whole number of years", s.line);
    }
    return static_cast<int>(v);
}

/// An ogive given by its 50% and 95% points, or by a and b on the logit scale.
Ogive ogive(const Ini::Section& s) {
    auto x50 = Ini::number(s, "l50");
    if (!x50) {
        x50 = Ini::number(s, "a50");
    }
    auto x95 = Ini::number(s, "l95");
    if (!x95) {
        x95 = Ini::number(s, "a95");
    }
    if (x50 && x95) {
        return Ogive::from_points(*x50, *x95);
    }
    Ogive o = Ogive::from_points(0, 1);
    auto a = Ini::number(s, "a");
    auto b = Ini::number(s, "b");
    if (a && b) {
        o.a = *a;
        o.b = *b;
        return o;
    }
    // A table at age stands alone; give the ogive no effect so the table rules.
    o.a = 50;
    o.b = 0;
    return o;
}

void table(const Ini::Section* s, const char* key, std::vector<double>& target, int ages) {
    if (!s) {
        return;
    }
    auto v = Ini::numbers(*s, key);
    if (!v) {
        return;
    }
    if (static_cast<int>(v->size()) != ages) {
        throw InputError("[" + s->name + "] " + key + " gives " + std::to_string(v->size()) +
                             " values for " + std::to_string(ages) + " ages",
                         s->line);
    }
    target = *v;
}

}  // namespace

Stock load_stock(const Ini& ini) {
    Stock st;
    const auto& stock = need_section(ini, "stock");
    st.name = Ini::text(stock, "name").value_or("stock");
    if (auto u = Ini::text(stock, "length unit")) {
        st.length_unit = units::parse_length(*u);
    }
    if (auto u = Ini::text(stock, "weight unit")) {
        st.weight_unit = units::parse_weight(*u);
    }
    if (auto u = Ini::text(stock, "numbers")) {
        st.count = units::parse_count(*u);
    }
    auto& b = st.biology;
    b.first_age = whole(Ini::number(stock, "first age").value_or(1), stock, "first age");
    b.last_age = whole(Ini::need(stock, "last age"), stock, "last age");
    if (b.last_age < b.first_age) {
        throw InputError("[stock] last age comes before first age", stock.line);
    }
    b.plus_group = Ini::flag(stock, "plus group").value_or(true);
    b.spawning = Ini::number(stock, "spawning").value_or(0);
    if (b.spawning < 0 || b.spawning >= 1) {
        throw InputError("[stock] spawning is a share of the year, from 0 up to 1", stock.line);
    }
    st.fbar_from = whole(Ini::number(stock, "fbar from").value_or(b.first_age), stock, "fbar from");
    st.fbar_to = whole(Ini::number(stock, "fbar to").value_or(b.last_age), stock, "fbar to");
    if (st.fbar_from < b.first_age || st.fbar_to > b.last_age || st.fbar_from > st.fbar_to) {
        throw InputError("[stock] the F-bar ages must lie within the stock's ages", stock.line);
    }

    const auto& growth = need_section(ini, "growth");
    b.growth.model = parse_growth_model(Ini::text(growth, "model").value_or("von bertalanffy"));
    b.growth.linf = Ini::need(growth, "linf");
    b.growth.k = Ini::need(growth, "k");
    b.growth.t0 = Ini::number(growth, "t0").value_or(0);
    if (!(b.growth.linf > 0) || !(b.growth.k > 0)) {
        throw InputError("[growth] linf and k must be positive", growth.line);
    }

    const auto& lw = need_section(ini, "length weight");
    b.length_weight.a = Ini::need(lw, "a");
    b.length_weight.b = Ini::need(lw, "b");

    const auto* maturity = ini.section("maturity");
    const auto* selectivity = ini.section("selectivity");
    b.maturity = maturity ? ogive(*maturity) : Ogive::from_points(0, 1);
    b.selectivity = selectivity ? ogive(*selectivity) : Ogive::from_points(0, 1);

    const auto* mortality = ini.section("mortality");
    if (mortality) {
        st.max_age = Ini::number(*mortality, "max age");
        auto m = Ini::number(*mortality, "m");
        if (m) {
            b.m = *m;
        } else if (st.max_age) {
            b.m = then_max_age(*st.max_age);
        }
    }
    if (b.m < 0) {
        throw InputError("[mortality] m cannot be negative");
    }

    st.schedule = schedule(b);
    int ages = b.last_age - b.first_age + 1;
    const auto* at_age = ini.section("at age");
    table(at_age, "catch weight", st.schedule.catch_weight, ages);
    table(at_age, "stock weight", st.schedule.stock_weight, ages);
    table(at_age, "maturity", st.schedule.maturity, ages);
    table(at_age, "selectivity", st.schedule.selectivity, ages);
    table(at_age, "m", st.schedule.m, ages);
    st.schedule.validate();

    if (const auto* r = ini.section("recruitment")) {
        auto model = parse_recruitment(Ini::text(*r, "model").value_or("beverton-holt"));
        st.recruitment_sigma = Ini::number(*r, "sigma").value_or(0);
        st.recruitment_rho = Ini::number(*r, "rho").value_or(0);
        if (st.recruitment_sigma < 0 || !(st.recruitment_rho > -1 && st.recruitment_rho < 1)) {
            throw InputError("[recruitment] sigma cannot be negative and rho lies between -1 and 1",
                             r->line);
        }
        auto h = Ini::number(*r, "steepness");
        auto r0 = Ini::number(*r, "r0");
        if (h || r0) {
            if (!h || !r0 || model != Recruitment::beverton_holt) {
                throw InputError(
                    "[recruitment] steepness and r0 go together, with the "
                    "beverton-holt model",
                    r->line);
            }
            double phi0 = per_recruit(st.schedule, 0).ssb;
            st.recruitment = StockRecruit::beverton_holt_from(*h, *r0, phi0);
        } else {
            st.recruitment = StockRecruit{model, Ini::need(*r, "a"), Ini::need(*r, "b")};
        }
    }
    st.unused = ini.unused();
    return st;
}

double Stock::tonnes(double numbers_times_weight) const {
    return units::tonnes(numbers_times_weight, count, weight_unit);
}

double Stock::linf_cm() const {
    return units::convert(biology.growth.linf, length_unit, units::Length::cm);
}

Stock read_stock(const std::filesystem::path& path) {
    try {
        return load_stock(Ini::read(path));
    } catch (const InputError& e) {
        throw e.from(path.filename().string());
    }
}

}  // namespace ow
