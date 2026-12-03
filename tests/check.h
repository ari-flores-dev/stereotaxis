#pragma once
// Tiny dependency-free test helpers. Each test binary returns non-zero if any
// CHECK failed, which is all CTest needs.

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>

namespace check {
inline int& failures() {
  static int n = 0;
  return n;
}
inline int finish() {
  if (failures() == 0) std::cout << "OK\n";
  else std::cout << failures() << " check(s) failed\n";
  return failures() == 0 ? 0 : 1;
}
inline std::filesystem::path tmpDir() {
  const char* d = std::getenv("STX_TEST_TMP");
  return d ? std::filesystem::path(d) : std::filesystem::temp_directory_path();
}
}  // namespace check

#define CHECK(cond)                                                                \
  do {                                                                             \
    if (!(cond)) {                                                                 \
      std::cerr << __FILE__ << ":" << __LINE__ << ": CHECK(" #cond ") failed\n";   \
      ++check::failures();                                                         \
    }                                                                              \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                      \
  do {                                                                             \
    const double va_ = (a), vb_ = (b);                                             \
    if (!(std::abs(va_ - vb_) <= (tol))) {                                         \
      std::cerr << __FILE__ << ":" << __LINE__ << ": " #a " = " << va_             \
                << " not within " << (tol) << " of " #b " = " << vb_ << "\n";      \
      ++check::failures();                                                         \
    }                                                                              \
  } while (0)

#define CHECK_VEC_NEAR(a, b, tol) CHECK_NEAR(((a) - (b)).norm(), 0.0, tol)

#define CHECK_THROWS(expr)                                                         \
  do {                                                                             \
    bool threw_ = false;                                                           \
    try { (void)(expr); } catch (...) { threw_ = true; }                           \
    if (!threw_) {                                                                 \
      std::cerr << __FILE__ << ":" << __LINE__ << ": expected throw: " #expr "\n"; \
      ++check::failures();                                                         \
    }                                                                              \
  } while (0)
