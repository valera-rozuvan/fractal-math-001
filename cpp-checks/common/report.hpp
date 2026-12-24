// One row per checked quantity:   label | quantity | paper | computed | verdict
//
// Verdicts
//   ok     an identity holds to working precision, or the computed value rounds to what the paper prints
//   ok~    the paper leaves part of the setup open; the computed value lies in the stated band
//   DIFF   the computed value disagrees with the number the paper prints
//   FAIL   a statement that must hold does not
//   note   no number in the paper to compare with; the value is reported
// The exit status of a program is 1 if any row is DIFF or FAIL.
#pragma once

#include "mp.hpp"

#include <chrono>
#include <string>

namespace sd {

class Report {
 public:
  Report(const std::string& label, const std::string& title);

  // rows that follow carry this label (programs that serve several statements)
  void label(const std::string& label);

  // err must be below 2^-(BITS - slack): an identity, up to `slack` bits of rounding
  void identity(const std::string& what, const Real& err, int slack = 48);
  // value <= bound
  void below(const std::string& what, const Real& value, const Real& bound, const std::string& paper = "");
  // the computed value must round to the decimal number the paper prints ("0.3257", "2e-12", "-1.46")
  void digits(const std::string& what, const std::string& paper, const Real& computed);
  // integers that must be equal
  void count(const std::string& what, long long paper, long long computed);
  // lo <= computed <= hi; `mine` says which part of the setup was chosen here
  void band(const std::string& what, const std::string& paper, const Real& computed, const Real& lo,
            const Real& hi, const std::string& mine);
  // a yes/no statement
  void truth(const std::string& what, bool ok, const std::string& computed = "", const std::string& paper = "");
  // the same for a statement about a setup the paper leaves open: a miss is DIFF, a hit ok~
  void truth_band(const std::string& what, bool ok, const std::string& computed, const std::string& paper,
                  const std::string& mine);
  void note(const std::string& what, const std::string& computed, const std::string& paper = "");

  int done();  // prints the summary line, returns the exit status

 private:
  void row(const std::string& what, const std::string& paper, const std::string& computed, const std::string& verdict);
  std::string label_;
  int ok_ = 0, band_ = 0, diff_ = 0, fail_ = 0, note_ = 0;
  std::chrono::steady_clock::time_point start_;
  std::string first_label_;
};

// "2^-251.3": the size of an error as a power of two
std::string as_pow2(const Real& err);
// the value and the unit of the last printed digit of a decimal string
void parse_decimal(const std::string& s, Real& value, Real& unit);
// 12,345
std::string with_commas(long long v);

}  // namespace sd
