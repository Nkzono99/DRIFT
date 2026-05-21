#define OH_LIB_LEVEL 3
#include "ohhelp_f.h"

!> DRIFT-local OhHelp boundary.
!>
!> Keep direct OhHelp imports behind this module so the simulator can evolve a
!> DRIFT-specific spatial decomposition layer without spreading `ohhelp_f.h`
!> includes across physics and I/O modules.
module drift_ohhelp
  use ohhelp3
  implicit none
end module drift_ohhelp
