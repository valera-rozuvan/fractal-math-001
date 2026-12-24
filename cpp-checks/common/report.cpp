#include "report.hpp"

#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace sd {

namespace {
std::string pad(const std::string& s, std::size_t w) { return s.size() >= w ? s : s + std::string(w - s.size(), ' '); }
}  // namespace

std::string as_pow2(const Real& err) {
  if (err == 0) return "0";
  const double b = dbl(log(bmp::abs(err)) / LN2());
  char buf[48];
  std::snprintf(buf, sizeof buf, "2^%.1f", b);
  return buf;
}

void parse_decimal(const std::string& s, Real& value, Real& unit) {
  std::string mant = s;
  int e = 0;
  const std::size_t epos = s.find_first_of("eE");
  if (epos != std::string::npos) {
    mant = s.substr(0, epos);
    e = std::stoi(s.substr(epos + 1));
  }
  const std::size_t dot = mant.find('.');
  const int decimals = dot == std::string::npos ? 0 : static_cast<int>(mant.size() - dot - 1);
  value = Real(mant) * pow(Real(10), e);
  unit = pow(Real(10), e - decimals);
}

std::string with_commas(long long v) {
  std::string s = std::to_string(v < 0 ? -v : v);
  for (int i = static_cast<int>(s.size()) - 3; i > 0; i -= 3) s.insert(static_cast<std::size_t>(i), ",");
  return v < 0 ? "-" + s : s;
}

Report::Report(const std::string& label, const std::string& title)
    : label_(label), start_(std::chrono::steady_clock::now()), first_label_(label) {
  std::cout << "== " << label << "  " << title << "  [" << BITS << " bits]\n";
}

void Report::label(const std::string& label) { label_ = label; }

void Report::row(const std::string& what, const std::string& paper, const std::string& computed,
                 const std::string& verdict) {
  std::cout << pad(label_, 22) << " | " << pad(what, 66) << " | " << pad(paper, 22) << " | " << pad(computed, 26)
            << " | " << verdict << std::endl;
  if (verdict == "ok") ++ok_;
  else if (verdict == "ok~") ++band_;
  else if (verdict == "DIFF") ++diff_;
  else if (verdict == "FAIL") ++fail_;
  else ++note_;
}

void Report::identity(const std::string& what, const Real& err, int slack) {
  const bool ok = bmp::abs(err) <= pow2(-(BITS - slack));
  row(what, "= 0", as_pow2(err), ok ? "ok" : "FAIL");
}

void Report::below(const std::string& what, const Real& value, const Real& bound, const std::string& paper) {
  row(what, paper.empty() ? "<= " + str(bound, 6) : paper, str(value, 8), value <= bound ? "ok" : "FAIL");
}

void Report::digits(const std::string& what, const std::string& paper, const Real& computed) {
  Real value, unit;
  parse_decimal(paper, value, unit);
  const bool ok = bmp::abs(computed - value) <= unit * Real("0.500000001");
  // show the computed value with four digits more than the paper prints
  int sig = 4;
  if (computed != 0 && unit != 0) {
    const Real r = log(bmp::abs(computed) / unit) / log(Real(10));
    sig = static_cast<int>(dbl(r)) + 5;
    if (sig < 4) sig = 4;
  }
  row(what, paper, str(computed, sig), ok ? "ok" : "DIFF");
}

void Report::count(const std::string& what, long long paper, long long computed) {
  row(what, with_commas(paper), with_commas(computed), paper == computed ? "ok" : "DIFF");
}

void Report::band(const std::string& what, const std::string& paper, const Real& computed, const Real& lo,
                  const Real& hi, const std::string& mine) {
  const bool ok = computed >= lo && computed <= hi;
  row(what + "  {" + mine + "}", paper, str(computed, 6), ok ? "ok~" : "DIFF");
}

void Report::truth(const std::string& what, bool ok, const std::string& computed, const std::string& paper) {
  row(what, paper, computed.empty() ? (ok ? "yes" : "no") : computed, ok ? "ok" : "FAIL");
}

void Report::truth_band(const std::string& what, bool ok, const std::string& computed, const std::string& paper,
                        const std::string& mine) {
  row(what + "  {" + mine + "}", paper, computed, ok ? "ok~" : "DIFF");
}

void Report::note(const std::string& what, const std::string& computed, const std::string& paper) {
  row(what, paper, computed, "note");
}

int Report::done() {
  const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.1f s", sec);
  std::cout << "-- " << first_label_ << ": " << ok_ << " ok, " << band_ << " ok~, " << diff_ << " DIFF, " << fail_
            << " FAIL, " << note_ << " note  (" << buf << ")\n\n";
  return (diff_ + fail_) > 0 ? 1 : 0;
}

}  // namespace sd
