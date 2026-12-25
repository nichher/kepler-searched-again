// Original (vcr_old) and changed (vcr) thinning side by side in one program.
#pragma once
#define vcr vcr_old
#include "orig/vc_reader/include/vc_reader/thinning.hpp"
#include "orig/vc_reader/include/vc_reader/distance_transform.hpp"
#undef vcr
#include "new/vc_reader/include/vc_reader/thinning.hpp"
#include "new/vc_reader/include/vc_reader/distance_transform.hpp"
