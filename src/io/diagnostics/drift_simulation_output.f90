module drift_simulation_output
  use drift_kinds, only: dp
  implicit none
  private
  public :: write_escape_diagnostics, ensure_output_directory

contains

  subroutine write_escape_diagnostics(unit, escape_boundary_count, escape_boundary_charge)
    integer, intent(in) :: unit
    real(dp), intent(in) :: escape_boundary_count(6)
    real(dp), intent(in) :: escape_boundary_charge(6)

    write (unit, "(A,6(ES24.16,','))") "escape_boundary_count=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_count
    write (unit, "(A,6(ES24.16,','))") "escape_boundary_charge=x_min,x_max,y_min,y_max,z_min,z_max,", &
      escape_boundary_charge
  end subroutine write_escape_diagnostics

  subroutine ensure_output_directory(directory)
    character(len=*), intent(in) :: directory
    character(len=512) :: command
    integer :: exitstat

    if (len_trim(directory) == 0) return
    if (is_windows()) then
      command = 'cmd /c if not exist "'//trim(directory)//'" mkdir "'//trim(directory)//'"'
    else
      command = 'mkdir -p "'//trim(directory)//'"'
    end if
    call execute_command_line(trim(command), exitstat=exitstat)
    if (exitstat /= 0) error stop "failed to create output directory"
  end subroutine ensure_output_directory

  logical function is_windows()
    character(len=64) :: os_name

    os_name = ""
    call get_environment_variable("OS", os_name)
    is_windows = index(os_name, "Windows") > 0 .or. index(os_name, "windows") > 0 .or. &
        index(os_name, "WINDOWS") > 0
  end function is_windows
end module drift_simulation_output
