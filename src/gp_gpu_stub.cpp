// CPU-only build: no CUDA. `make GPU=1` compiles gp_gpu.cu instead.
#include <stdexcept>

#include "gp_gpu.h"

namespace pl {

bool gpu_available(std::string* why) {
  if (why) *why = "this placer was built without CUDA (make GPU=1)";
  return false;
}

void nesterov_gpu(const NesterovInput&, NesterovOutput&, bool) {
  throw std::runtime_error("this placer was built without CUDA (make GPU=1)");
}

}  // namespace pl
