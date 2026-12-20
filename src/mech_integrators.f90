!> Hand-written integrators shared by every program.
!>
!> * rk4_step       classic fixed-step Runge-Kutta, 4th order
!> * dopri5         adaptive Dormand-Prince 5(4) with an error controller
!> * leapfrog_step  Stormer-Verlet in drift-kick-drift form, 2nd order, symplectic
!> * yoshida4_step  Yoshida's 4th order triple jump built from three leapfrog steps
!>
!> The Julia side (julia/common.jl) repeats the same arithmetic in the same
!> order, so a run in each language agrees step for step to rounding error.
module mech_integrators
  use mech_kinds, only: dp
  implicit none
  private
  public :: rhs_t, accel_t
  public :: rk4_step, dopri5, leapfrog_step, yoshida4_step
  public :: dopri5_accepted, dopri5_rejected

  abstract interface
    !> First-order system dy/dt = f(t, y).
    subroutine rhs_t(t, y, dydt)
      import :: dp
      real(dp), intent(in) :: t
      real(dp), intent(in) :: y(:)
      real(dp), intent(out) :: dydt(:)
    end subroutine rhs_t

    !> Acceleration of a separable system q'' = a(q) (unit masses, or masses folded in).
    subroutine accel_t(q, a)
      import :: dp
      real(dp), intent(in) :: q(:)
      real(dp), intent(out) :: a(:)
    end subroutine accel_t
  end interface

  !> Step counters of the most recent dopri5 calls (reset by the caller if needed).
  integer :: dopri5_accepted = 0
  integer :: dopri5_rejected = 0

  ! Yoshida (1990) triple-jump weights, written out so both languages use the same numbers.
  real(dp), parameter :: yw1 = 1.3512071919596578_dp
  real(dp), parameter :: yw0 = -1.7024143839193153_dp

contains

  !> One classic RK4 step of size h from (t, y). y is overwritten.
  subroutine rk4_step(f, t, y, h)
    procedure(rhs_t) :: f
    real(dp), intent(in) :: t, h
    real(dp), intent(inout) :: y(:)
    real(dp), dimension(size(y)) :: k1, k2, k3, k4

    call f(t, y, k1)
    call f(t + h/2, y + (h/2)*k1, k2)
    call f(t + h/2, y + (h/2)*k2, k3)
    call f(t + h, y + h*k3, k4)
    y = y + (h/6)*(k1 + 2*k2 + 2*k3 + k4)
  end subroutine rk4_step

  !> Adaptive Dormand-Prince 5(4) from t to tend. On return t = tend and y is the
  !> solution there. h is the step to try first and comes back as the next step to try.
  subroutine dopri5(f, t, y, tend, rtol, atol, h)
    procedure(rhs_t) :: f
    real(dp), intent(inout) :: t
    real(dp), intent(inout) :: y(:)
    real(dp), intent(in) :: tend, rtol, atol
    real(dp), intent(inout) :: h

    real(dp), parameter :: c2 = 1.0_dp/5, c3 = 3.0_dp/10, c4 = 4.0_dp/5, c5 = 8.0_dp/9
    real(dp), parameter :: a21 = 1.0_dp/5
    real(dp), parameter :: a31 = 3.0_dp/40, a32 = 9.0_dp/40
    real(dp), parameter :: a41 = 44.0_dp/45, a42 = -56.0_dp/15, a43 = 32.0_dp/9
    real(dp), parameter :: a51 = 19372.0_dp/6561, a52 = -25360.0_dp/2187, &
                           a53 = 64448.0_dp/6561, a54 = -212.0_dp/729
    real(dp), parameter :: a61 = 9017.0_dp/3168, a62 = -355.0_dp/33, a63 = 46732.0_dp/5247, &
                           a64 = 49.0_dp/176, a65 = -5103.0_dp/18656
    real(dp), parameter :: a71 = 35.0_dp/384, a73 = 500.0_dp/1113, a74 = 125.0_dp/192, &
                           a75 = -2187.0_dp/6784, a76 = 11.0_dp/84
    real(dp), parameter :: e1 = 71.0_dp/57600, e3 = -71.0_dp/16695, e4 = 71.0_dp/1920, &
                           e5 = -17253.0_dp/339200, e6 = 22.0_dp/525, e7 = -1.0_dp/40

    real(dp), dimension(size(y)) :: k1, k2, k3, k4, k5, k6, k7, ynew, errv, sc
    real(dp) :: err, hh, fac
    logical :: last

    if (h <= 0) h = (tend - t)*1.0e-3_dp
    call f(t, y, k1)
    do
      if (t >= tend) exit
      hh = h
      last = .false.
      if (t + hh >= tend) then
        hh = tend - t
        last = .true.
      end if
      call f(t + c2*hh, y + hh*(a21*k1), k2)
      call f(t + c3*hh, y + hh*(a31*k1 + a32*k2), k3)
      call f(t + c4*hh, y + hh*(a41*k1 + a42*k2 + a43*k3), k4)
      call f(t + c5*hh, y + hh*(a51*k1 + a52*k2 + a53*k3 + a54*k4), k5)
      call f(t + hh, y + hh*(a61*k1 + a62*k2 + a63*k3 + a64*k4 + a65*k5), k6)
      ynew = y + hh*(a71*k1 + a73*k3 + a74*k4 + a75*k5 + a76*k6)
      call f(t + hh, ynew, k7)
      errv = hh*(e1*k1 + e3*k3 + e4*k4 + e5*k5 + e6*k6 + e7*k7)
      sc = atol + rtol*max(abs(y), abs(ynew))
      err = sqrt(sum((errv/sc)**2)/size(y))
      if (err <= 1.0_dp) then
        dopri5_accepted = dopri5_accepted + 1
        if (last) then
          t = tend
        else
          t = t + hh
        end if
        y = ynew
        k1 = k7
        fac = 0.9_dp*max(err, 1.0e-10_dp)**(-0.2_dp)
        fac = min(5.0_dp, max(0.2_dp, fac))
        ! Keep the controller's step for the next call even if the last one was clipped.
        if (.not. last) h = hh*fac
      else
        dopri5_rejected = dopri5_rejected + 1
        fac = 0.9_dp*err**(-0.2_dp)
        h = hh*max(0.2_dp, fac)
      end if
    end do
  end subroutine dopri5

  !> One Stormer-Verlet step, drift-kick-drift: q += h/2 v, v += h a(q), q += h/2 v.
  subroutine leapfrog_step(acc, q, v, h)
    procedure(accel_t) :: acc
    real(dp), intent(inout) :: q(:), v(:)
    real(dp), intent(in) :: h
    real(dp), dimension(size(q)) :: a

    q = q + (h/2)*v
    call acc(q, a)
    v = v + h*a
    q = q + (h/2)*v
  end subroutine leapfrog_step

  !> One step of Yoshida's 4th order method: leapfrog steps of w1 h, w0 h, w1 h.
  subroutine yoshida4_step(acc, q, v, h)
    procedure(accel_t) :: acc
    real(dp), intent(inout) :: q(:), v(:)
    real(dp), intent(in) :: h

    call leapfrog_step(acc, q, v, yw1*h)
    call leapfrog_step(acc, q, v, yw0*h)
    call leapfrog_step(acc, q, v, yw1*h)
  end subroutine yoshida4_step

end module mech_integrators
