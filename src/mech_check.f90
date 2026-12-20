!> Small check harness. Each program checks its own numbers against the exact
!> answer or a conserved quantity, prints PASS or FAIL per check, and stops with
!> a non-zero exit code if any check failed (so CI goes red).
module mech_check
  use mech_kinds, only: dp
  implicit none
  private
  public :: check_rel, check_abs, check_below, check_above, check_true, check_summary

  integer :: npass = 0, nfail = 0

contains

  subroutine report(pass, name, detail)
    logical, intent(in) :: pass
    character(len=*), intent(in) :: name, detail
    if (pass) then
      npass = npass + 1
      write (*, '(a)') 'PASS  '//name//'  '//detail
    else
      nfail = nfail + 1
      write (*, '(a)') 'FAIL  '//name//'  '//detail
    end if
  end subroutine report

  !> |got - expected| / |expected| <= tol
  subroutine check_rel(name, got, expected, tol)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: got, expected, tol
    character(len=160) :: d
    real(dp) :: err
    err = abs(got - expected)/abs(expected)
    write (d, '(a, es16.8, a, es16.8, a, es10.3, a, es9.2)') 'got', got, '  expected', expected, &
      '  rel err', err, '  tol', tol
    call report(err <= tol, name, trim(d))
  end subroutine check_rel

  !> |got - expected| <= tol
  subroutine check_abs(name, got, expected, tol)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: got, expected, tol
    character(len=160) :: d
    real(dp) :: err
    err = abs(got - expected)
    write (d, '(a, es16.8, a, es16.8, a, es10.3, a, es9.2)') 'got', got, '  expected', expected, &
      '  abs err', err, '  tol', tol
    call report(err <= tol, name, trim(d))
  end subroutine check_abs

  !> got <= limit
  subroutine check_below(name, got, limit)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: got, limit
    character(len=160) :: d
    write (d, '(a, es16.8, a, es10.3)') 'got', got, '  must be at most', limit
    call report(got <= limit, name, trim(d))
  end subroutine check_below

  !> got >= limit
  subroutine check_above(name, got, limit)
    character(len=*), intent(in) :: name
    real(dp), intent(in) :: got, limit
    character(len=160) :: d
    write (d, '(a, es16.8, a, es10.3)') 'got', got, '  must be at least', limit
    call report(got >= limit, name, trim(d))
  end subroutine check_above

  subroutine check_true(name, ok)
    character(len=*), intent(in) :: name
    logical, intent(in) :: ok
    call report(ok, name, '')
  end subroutine check_true

  !> Print the totals and stop with exit code 1 if anything failed.
  subroutine check_summary(program_name)
    character(len=*), intent(in) :: program_name
    write (*, '(a, i0, a, i0, a)') program_name//': ', npass, ' checks passed, ', nfail, ' failed'
    if (nfail > 0) error stop 1
  end subroutine check_summary

end module mech_check
