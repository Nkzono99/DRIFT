module drift_ohhelp_constants
  implicit none
  private

  integer, parameter :: OHHELP_REGION_COUNT = 2
  integer, parameter :: OHHELP_PRIMARY = 1
  integer, parameter :: OHHELP_SECONDARY = 2
  integer, parameter :: OHH_PRIMARY_MODE = 0
  integer, parameter :: OHH_SECONDARY_MODE = 1
  integer, parameter :: OHH_REQUIRES_BCAST = -1

  public :: OHHELP_PRIMARY
  public :: OHHELP_REGION_COUNT
  public :: OHHELP_SECONDARY
  public :: OHH_PRIMARY_MODE
  public :: OHH_REQUIRES_BCAST
  public :: OHH_SECONDARY_MODE
end module drift_ohhelp_constants
