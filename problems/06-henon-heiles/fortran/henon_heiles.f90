!> Henon-Heiles: H = (px^2 + py^2)/2 + (x^2 + y^2)/2 + x^2 y - y^3/3.
!>
!> 1. Poincare sections (x = 0, px > 0) at E = 1/12, 1/8 and 1/6, from orbits
!>    integrated with Yoshida's 4th order symplectic method.
!> 2. The largest Lyapunov exponent by Benettin's method (the tangent vector
!>    integrated with the variational equations and renormalised every unit
!>    of time) on a regular and on a chaotic orbit, both at E = 1/6.
!>
!> The force is a polynomial, so the Fortran and Julia runs do exactly the same
!> floating-point operations and agree bit for bit, chaos or not.
module henon_heiles_model
  use mech_kinds, only: dp
  implicit none
  real(dp) :: e_now = 0      ! the energy used by vy_minus_e
contains

  subroutine accel(q, a)
    real(dp), intent(in) :: q(:)
    real(dp), intent(out) :: a(:)
    a(1) = -q(1) - 2*q(1)*q(2)
    a(2) = -q(2) - q(1)**2 + q(2)**2
  end subroutine accel

  pure function energy(q, v) result(e)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: e
    e = (v(1)**2 + v(2)**2)/2 + (q(1)**2 + q(2)**2)/2 + q(1)**2*q(2) - q(2)**3/3
  end function energy

  !> Orbit and tangent vector: u = (x, y, px, py, dx, dy, dpx, dpy).
  subroutine rhs_tangent(t, u, f)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: f(:)
    f(1) = u(3)
    f(2) = u(4)
    f(3) = -u(1) - 2*u(1)*u(2)
    f(4) = -u(2) - u(1)**2 + u(2)**2
    f(5) = u(7)
    f(6) = u(8)
    f(7) = -(1 + 2*u(2))*u(5) - 2*u(1)*u(6)
    f(8) = -2*u(1)*u(5) - (1 - 2*u(2))*u(6)
  end subroutine rhs_tangent

  !> Cubic Hermite interpolant on one step: values ya, yb and slopes da, db, step h.
  pure function hermite(s, ya, da, yb, db, h) result(y)
    real(dp), intent(in) :: s, ya, da, yb, db, h
    real(dp) :: y
    y = (2*s**3 - 3*s**2 + 1)*ya + (s**3 - 2*s**2 + s)*h*da &
        + (-2*s**3 + 3*s**2)*yb + (s**3 - s**2)*h*db
  end function hermite

  !> Where in [0, 1] the interpolant crosses zero (ya < 0 <= yb), by bisection.
  pure function hermite_root(ya, da, yb, db, h) result(s)
    real(dp), intent(in) :: ya, da, yb, db, h
    real(dp) :: s, a, b
    integer :: i
    a = 0
    b = 1
    do i = 1, 60
      s = (a + b)/2
      if (hermite(s, ya, da, yb, db, h) < 0) then
        a = s
      else
        b = s
      end if
    end do
    s = (a + b)/2
  end function hermite_root

  !> V(0, y) - E: its roots bound the starting points on the y axis.
  function vy_minus_e(y) result(f)
    real(dp), intent(in) :: y
    real(dp) :: f
    f = y**2/2 - y**3/3 - e_now
  end function vy_minus_e

  !> Start on the y axis at (0, y0) with py = 0 and px > 0 fixed by the energy.
  pure function start(e, y0) result(u)
    real(dp), intent(in) :: e, y0
    real(dp) :: u(4)
    u = [0.0_dp, y0, sqrt(2*e - y0**2 + 2*y0**3/3), 0.0_dp]
  end function start

end module henon_heiles_model

program henon_heiles
  use mech_kinds, only: dp
  use mech_integrators, only: yoshida4_step, rk4_step
  use mech_special, only: bisect
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_below, check_above, check_summary
  use henon_heiles_model
  implicit none

  real(dp), parameter :: energies(3) = [1.0_dp/12, 1.0_dp/8, 1.0_dp/6]
  real(dp), parameter :: h = 0.01_dp, tsec = 1500.0_dp
  integer, parameter :: norb = 25
  real(dp), parameter :: y_reg = 0.1_dp, y_cha = -0.1_dp, e_le = 1.0_dp/6
  real(dp), parameter :: tle = 10000.0_dp
  real(dp) :: q(2), v(2), qo(2), vo(2), ao(2), an(2), u(4), e0, ylo, yhi, y0, s, t
  real(dp) :: drift(3), lam(2, 2), lam_t(1000, 2)
  integer :: ie, k, i, nsteps, us, ur

  ! ---- Poincare sections --------------------------------------------------
  call csv_open(us, 'henon_heiles_section.csv', 'energy_index,orbit,t,y,py')
  nsteps = nint(tsec/h)
  do ie = 1, 3
    e_now = energies(ie)
    ! Brackets chosen so no midpoint lands exactly on a root: at E = 1/6 the
    ! root y = -1/2 would be the first midpoint of [-1, 0], where the shared
    ! bisect in Fortran and in Julia step different ways on f = 0.
    ylo = bisect(vy_minus_e, -1.0_dp, -0.01_dp, 1.0e-14_dp)
    yhi = bisect(vy_minus_e, 0.01_dp, 1.0_dp, 1.0e-14_dp)
    drift(ie) = 0
    do k = 1, norb
      y0 = ylo + (yhi - ylo)*(k - 0.5_dp)/norb
      u = start(energies(ie), y0)
      q = u(1:2)
      v = u(3:4)
      e0 = energy(q, v)
      do i = 1, nsteps
        qo = q
        vo = v
        call yoshida4_step(accel, q, v, h)
        if (mod(i, 10) == 0) drift(ie) = max(drift(ie), abs(energy(q, v) - e0)/e0)
        if (qo(1) < 0 .and. q(1) >= 0) then
          call accel(qo, ao)
          call accel(q, an)
          s = hermite_root(qo(1), vo(1), q(1), v(1), h)
          t = (i - 1 + s)*h
          call csv_row(us, [real(ie, dp), real(k, dp), t, &
                            hermite(s, qo(2), vo(2), q(2), v(2), h), &
                            hermite(s, vo(2), ao(2), v(2), an(2), h)])
        end if
      end do
    end do
  end do
  call csv_close(us)

  ! ---- Lyapunov exponents ---------------------------------------------------
  call benettin(y_reg, lam(:, 1))
  call benettin(y_cha, lam(:, 2))
  call csv_open(us, 'henon_heiles_lyapunov.csv', 't,lambda_regular,lambda_chaotic')
  do i = 1, size(lam_t, 1)
    call csv_row(us, [i*10.0_dp, lam_t(i, 1), lam_t(i, 2)])
  end do
  call csv_close(us)

  call csv_open(ur, 'henon_heiles_results.csv', 'name,value')
  do ie = 1, 3
    call result_put(ur, 'energy_drift_'//achar(48 + ie), drift(ie))
  end do
  call result_put(ur, 'lambda_regular_1000', lam(1, 1))
  call result_put(ur, 'lambda_regular_10000', lam(2, 1))
  call result_put(ur, 'lambda_chaotic_1000', lam(1, 2))
  call result_put(ur, 'lambda_chaotic_10000', lam(2, 2))
  call csv_close(ur)

  ! Yoshida 4 with h = 0.01: the energy error is of order h^4 = 1e-8 and does not grow.
  call check_below('Yoshida 4, E = 1/12: largest relative energy error', drift(1), 1.0e-7_dp)
  call check_below('Yoshida 4, E = 1/8: largest relative energy error', drift(2), 1.0e-7_dp)
  call check_below('Yoshida 4, E = 1/6: largest relative energy error', drift(3), 1.0e-7_dp)
  call check_below('regular orbit: |lambda| at t = 10^4', abs(lam(2, 1)), 5.0e-3_dp)
  call check_below('regular orbit: lambda(10^4) / lambda(10^3), dying away', abs(lam(2, 1)/lam(1, 1)), 0.3_dp)
  call check_above('chaotic orbit: lambda at t = 10^4', lam(2, 2), 0.02_dp)
  call check_above('chaotic orbit: lambda(10^4) / lambda(10^3), not dying away', lam(2, 2)/lam(1, 2), 0.5_dp)
  call check_summary('henon_heiles')

contains

  !> Benettin's method from (0, y0) at E = 1/6, tangent vector (1, 0, 0, 0).
  !> lam(1) is the estimate at t = 1000, lam(2) at t = 10000; lam_t(:, j) keeps
  !> the running estimate every 10 time units.
  subroutine benettin(y0, lamv)
    real(dp), intent(in) :: y0
    real(dp), intent(out) :: lamv(2)
    real(dp) :: w(8), nrm, sumlog, tt
    integer :: j, n, col
    col = merge(1, 2, y0 == y_reg)
    w(1:4) = start(e_le, y0)
    w(5:8) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
    sumlog = 0
    n = nint(tle/h)
    do j = 1, n
      tt = (j - 1)*h
      call rk4_step(rhs_tangent, tt, w, h)
      if (mod(j, 100) == 0) then
        nrm = sqrt(w(5)**2 + w(6)**2 + w(7)**2 + w(8)**2)
        sumlog = sumlog + log(nrm)
        w(5:8) = w(5:8)/nrm
        if (mod(j, 1000) == 0) lam_t(j/1000, col) = sumlog/(j*h)
        if (j == n/10) lamv(1) = sumlog/(j*h)
      end if
    end do
    lamv(2) = sumlog/(n*h)
  end subroutine benettin

end program henon_heiles
