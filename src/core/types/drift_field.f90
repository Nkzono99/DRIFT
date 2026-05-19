module drift_field
  use drift_kinds, only: dp
  implicit none
  private

  public :: t_UniformField
  public :: make_uniform_field

  type :: t_UniformField
    real(dp) :: electric(3) = 0.0_dp
    real(dp) :: magnetic(3) = 0.0_dp
  end type t_UniformField

contains

  pure function make_uniform_field(electric, magnetic) result(field)
    real(dp), intent(in) :: electric(3)
    real(dp), intent(in) :: magnetic(3)
    type(t_UniformField) :: field

    field%electric = electric
    field%magnetic = magnetic
  end function make_uniform_field
end module drift_field

