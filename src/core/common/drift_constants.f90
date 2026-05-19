module drift_constants
  use drift_kinds, only: dp
  implicit none
  private

  real(dp), parameter, public :: pi = 3.141592653589793238462643383279502884197_dp
  real(dp), parameter, public :: elementary_charge = 1.602176634e-19_dp
end module drift_constants

