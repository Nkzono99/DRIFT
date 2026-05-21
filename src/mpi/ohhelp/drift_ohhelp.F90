#define OH_LIB_LEVEL 3
#include "ohhelp_f.h"

!> DRIFT-local OhHelp boundary.
!>
!> Keep direct OhHelp imports behind this module so the simulator can evolve a
!> DRIFT-specific spatial decomposition layer without spreading `ohhelp_f.h`
!> includes across physics and I/O modules.
module drift_ohhelp
  use ohhelp3
  use oh_type, only: oh_mycomm, oh_particle, OH_PCL_ALIVE, OH_PCL_INJECTED, OH_PCL_TO_BE_ACCUMULATED, &
    OH_PCL_TO_BE_ACCUMULATED_AS_ANTIPCL, OH_PCL_TO_BE_ACCUMULATED_TO_COND, &
    OH_PCL_TO_BE_ACCUMULATED_TO_COND_AS_ANTIPCL
  implicit none
end module drift_ohhelp
