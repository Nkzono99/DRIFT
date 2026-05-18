module test_helpers
  use drift_kinds, only: dp
  implicit none
  private

  public :: assert_close
  public :: assert_close_vec
  public :: assert_equal_int
  public :: assert_true
  public :: ensure_directory

contains

  subroutine assert_close(label, actual, expected, tolerance)
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: actual
    real(dp), intent(in) :: expected
    real(dp), intent(in), optional :: tolerance
    real(dp) :: tol

    tol = 1.0e-12_dp
    if (present(tolerance)) tol = tolerance

    if (abs(actual - expected) > tol) then
      print *, "assert_close failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      print *, "  tolerance:", tol
      error stop 1
    end if
  end subroutine assert_close

  subroutine assert_close_vec(label, actual, expected, tolerance)
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: actual(:)
    real(dp), intent(in) :: expected(:)
    real(dp), intent(in), optional :: tolerance
    real(dp) :: tol

    tol = 1.0e-12_dp
    if (present(tolerance)) tol = tolerance

    if (size(actual) /= size(expected)) then
      print *, "assert_close_vec size mismatch: ", trim(label)
      error stop 1
    end if

    if (any(abs(actual - expected) > tol)) then
      print *, "assert_close_vec failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      print *, "  tolerance:", tol
      error stop 1
    end if
  end subroutine assert_close_vec

  subroutine assert_equal_int(label, actual, expected)
    character(len=*), intent(in) :: label
    integer, intent(in) :: actual
    integer, intent(in) :: expected

    if (actual /= expected) then
      print *, "assert_equal_int failed: ", trim(label)
      print *, "  actual:   ", actual
      print *, "  expected: ", expected
      error stop 1
    end if
  end subroutine assert_equal_int

  subroutine assert_true(label, condition)
    character(len=*), intent(in) :: label
    logical, intent(in) :: condition

    if (.not. condition) then
      print *, "assert_true failed: ", trim(label)
      error stop 1
    end if
  end subroutine assert_true

  subroutine ensure_directory(directory)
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
    if (exitstat /= 0) then
      print *, "failed to create directory: ", trim(directory)
      error stop 1
    end if
  end subroutine ensure_directory

  logical function is_windows()
    character(len=64) :: os_name

    os_name = ""
    call get_environment_variable("OS", os_name)
    is_windows = index(os_name, "Windows") > 0 .or. index(os_name, "windows") > 0 .or. &
        index(os_name, "WINDOWS") > 0
  end function is_windows
end module test_helpers
