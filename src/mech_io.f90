!> CSV output. Every program writes into output/fortran/ (run from the repo root).
!> Numbers are written with 17 significant digits so they read back exactly.
module mech_io
  use mech_kinds, only: dp
  implicit none
  private
  public :: out_path, csv_open, csv_row, csv_close, result_put

  character(len=*), parameter :: out_dir = 'output/fortran/'

contains

  function out_path(name) result(path)
    character(len=*), intent(in) :: name
    character(len=:), allocatable :: path
    path = out_dir//name
  end function out_path

  !> Open output/fortran/<name> for writing and write the header line.
  subroutine csv_open(u, name, header)
    integer, intent(out) :: u
    character(len=*), intent(in) :: name, header
    integer :: ios

    open (newunit=u, file=out_path(name), status='replace', action='write', &
          form='formatted', iostat=ios)
    if (ios /= 0) then
      write (*, '(a)') 'cannot open '//out_path(name)//': run from the repo root'
      error stop 2
    end if
    write (u, '(a)') header
  end subroutine csv_open

  !> One row of numbers, comma separated.
  subroutine csv_row(u, x)
    integer, intent(in) :: u
    real(dp), intent(in) :: x(:)
    write (u, '(*(es24.16e3, :, ","))') x
  end subroutine csv_row

  subroutine csv_close(u)
    integer, intent(in) :: u
    close (u)
  end subroutine csv_close

  !> One named result, "name,value", for the Julia side to compare against.
  subroutine result_put(u, name, x)
    integer, intent(in) :: u
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: x
    write (u, '(a, ",", es24.16e3)') name, x
  end subroutine result_put

end module mech_io
