!> Mercury's perihelion advance from the first general-relativistic correction.
!>
!> Units: semi-major axis a = 1, GM = 1, so one Newtonian orbit takes 2 pi.
!> The force per unit mass is -r/r^3 (1 + 3 h^2/(c~^2 r^2)), with h the angular
!> momentum fixed by the start and c~^2 = c^2 a/(GM). Its orbit equation is the
!> exact Schwarzschild one, u'' + u = 1/h^2 + 3 u^2/c~^2 (u = 1/r). The force
!> depends on position only, so Yoshida's symplectic method applies.
!>
!> The perihelion direction is read from the Runge-Lenz vector at each
!> perihelion passage (r.v changes sign from - to +), and the advance per orbit
!> is the slope of a straight-line fit. It is compared with the exact advance,
!> an elliptic integral, and with the first-order formula 6 pi/(c~^2 (1 - e^2)).
module perihelion_model
  use mech_kinds, only: dp, pi, twopi
  use mech_integrators, only: yoshida4_step, dopri5
  use mech_special, only: ellipk
  implicit none
  real(dp), parameter :: ecc = 0.205630_dp
  ! SI data for Mercury and the Sun
  real(dp), parameter :: gm_sun = 1.32712440018e20_dp, c_light = 299792458.0_dp
  real(dp), parameter :: a_merc = 5.7909e10_dp, period_days = 87.969_dp
  real(dp), parameter :: orbits_per_century = 36525.0_dp/period_days
  real(dp), parameter :: arcsec = 180.0_dp/pi*3600.0_dp
  real(dp) :: kgr = 0      ! 3 h^2 / c~^2, or 0 for Newton
contains

  subroutine accel(q, a)
    real(dp), intent(in) :: q(:)
    real(dp), intent(out) :: a(:)
    real(dp) :: r2, r, f
    r2 = q(1)**2 + q(2)**2
    r = sqrt(r2)
    f = -(1 + kgr/r2)/(r2*r)
    a(1) = f*q(1)
    a(2) = f*q(2)
  end subroutine accel

  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1:2) = u(3:4)
    call accel(u(1:2), dudt(3:4))
  end subroutine rhs

  !> Energy per unit mass: V = -1/r - h^2/(c~^2 r^3) = -1/r - (kgr/3)/r^3.
  pure function energy(q, v) result(e)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: e, r
    r = sqrt(q(1)**2 + q(2)**2)
    e = (v(1)**2 + v(2)**2)/2 - 1/r - kgr/(3*r**3)
  end function energy

  !> Runge-Lenz vector v x L - r/|r| in the plane (GM = 1).
  pure function runge_lenz(q, v) result(a)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: a(2), h, r
    h = q(1)*v(2) - q(2)*v(1)
    r = sqrt(q(1)**2 + q(2)**2)
    a = [h*v(2) - q(1)/r, -h*v(1) - q(2)/r]
  end function runge_lenz

  !> Exact advance per orbit for the start at perihelion r = 1 - e, v = sqrt((1+e)/(1-e)).
  !> (du/dphi)^2 = (2/c2)(u - u1)(u2 - u)(u3 - u) with u2 = 1/(1 - e), so one radial
  !> period sweeps the angle 4 K(m)/sqrt((2/c2)(u3 - u1)), m = (u2 - u1)/(u3 - u1).
  function exact_advance(c2) result(adv)
    real(dp), intent(in) :: c2
    real(dp) :: adv, h, en, u1, u2, u3, s, p, m
    h = sqrt((1 - ecc)*(1 + ecc))
    u2 = 1/(1 - ecc)
    en = (1 + ecc)/(1 - ecc)/2 - u2 - h**2*u2**3/c2
    ! The cubic (2/c2) u^3 - u^2 + (2/h^2) u + 2E/h^2 has roots u1, u2, u3:
    ! their sum is c2/2 and their product -E c2/h^2.
    s = c2/2 - u2
    p = -en*c2/(h**2*u2)
    u3 = (s + sqrt(s**2 - 4*p))/2
    u1 = p/u3
    m = (u2 - u1)/(u3 - u1)
    adv = 4*ellipk(m)/sqrt(2*(u3 - u1)/c2) - twopi
  end function exact_advance

  pure function first_order(c2) result(adv)
    real(dp), intent(in) :: c2
    real(dp) :: adv
    adv = 6*pi/(c2*(1 - ecc**2))
  end function first_order

  pure function fit_slope(x, y) result(b)
    real(dp), intent(in) :: x(:), y(:)
    real(dp) :: b, xm, ym
    xm = sum(x)/size(x)
    ym = sum(y)/size(y)
    b = sum((x - xm)*(y - ym))/sum((x - xm)**2)
  end function fit_slope

  !> Perihelion angles ang(0:norb) (unwrapped). method 1: Yoshida 4 with nper
  !> steps per 2 pi; method 2: Dormand-Prince (rtol = atol = 1e-13) sampled at the
  !> same times. gr = .false. drops the correction. Also returns the largest
  !> relative changes of energy and of h.
  subroutine perihelia(c2, gr, method, norb, nper, ang, edrift, hdrift)
    real(dp), intent(in) :: c2
    logical, intent(in) :: gr
    integer, intent(in) :: method, norb, nper
    real(dp), intent(out) :: ang(0:norb), edrift, hdrift
    real(dp) :: q(2), v(2), u(4), ao(2), an(2), ai(2), e0, h0, dt, rvo, rvn, s, t, hd, th
    integer :: count, i

    q = [1 - ecc, 0.0_dp]
    v = [0.0_dp, sqrt((1 + ecc)/(1 - ecc))]
    h0 = q(1)*v(2)
    kgr = 0
    if (gr) kgr = 3*h0**2/c2
    e0 = energy(q, v)
    edrift = 0
    hdrift = 0
    ao = runge_lenz(q, v)
    ang(0) = atan2(ao(2), ao(1))
    dt = twopi/nper
    t = 0
    hd = 1.0e-3_dp
    rvo = 0
    count = 0
    i = 0
    do while (count < norb)
      i = i + 1
      ao = runge_lenz(q, v)
      rvo = q(1)*v(1) + q(2)*v(2)
      if (method == 1) then
        call yoshida4_step(accel, q, v, dt)
      else
        u = [q, v]
        call dopri5(rhs, t, u, i*dt, 1.0e-13_dp, 1.0e-13_dp, hd)
        q = u(1:2)
        v = u(3:4)
      end if
      if (mod(i, 10) == 0) then
        edrift = max(edrift, abs((energy(q, v) - e0)/e0))
        hdrift = max(hdrift, abs((q(1)*v(2) - q(2)*v(1) - h0)/h0))
      end if
      rvn = q(1)*v(1) + q(2)*v(2)
      if (rvo < 0 .and. rvn >= 0) then
        an = runge_lenz(q, v)
        s = -rvo/(rvn - rvo)
        ai = ao + s*(an - ao)
        th = atan2(ai(2), ai(1))
        count = count + 1
        ! unwrap: keep within pi of the previous perihelion
        ang(count) = th + twopi*nint((ang(count - 1) - th)/twopi)
      end if
    end do
  end subroutine perihelia

end module perihelion_model

program perihelion_precession
  use mech_kinds, only: dp
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_rel, check_below, check_summary
  use perihelion_model
  implicit none

  integer, parameter :: norb = 1000, nscale = 4
  real(dp), parameter :: c2_scale(nscale) = [200.0_dp, 1.0e3_dp, 1.0e4_dp, 1.0e5_dp]
  real(dp) :: c2m, n(norb + 1), ang_gr(0:norb), ang_nw(0:norb), ang_dp(0:norb), ang_dpn(0:norb)
  real(dp) :: ang(0:norb), angn(0:norb)
  real(dp) :: adv_y, adv_yn, adv_d, adv_dn, ed(4), hd(4), edum, hdum, exact_m
  real(dp) :: adv_s(nscale), ex_s(nscale), sec_y, sec_d, sec_1, adv_half, order_ratio
  integer :: i, k, u, ur

  c2m = c_light**2*a_merc/gm_sun
  do i = 0, norb
    n(i + 1) = i
  end do

  ! Mercury with Yoshida 4: GR on and off, same step, so the method's own
  ! (tiny) precession cancels in the difference.
  call perihelia(c2m, .true., 1, norb, 1000, ang_gr, ed(1), hd(1))
  call perihelia(c2m, .false., 1, norb, 1000, ang_nw, ed(2), hd(2))
  adv_y = fit_slope(n, ang_gr) - fit_slope(n, ang_nw)
  adv_yn = fit_slope(n, ang_nw)
  ! Mercury with Dormand-Prince
  call perihelia(c2m, .true., 2, norb, 1000, ang_dp, ed(3), hd(3))
  call perihelia(c2m, .false., 2, norb, 1000, ang_dpn, ed(4), hd(4))
  adv_d = fit_slope(n, ang_dp)
  adv_dn = fit_slope(n, ang_dpn)

  call csv_open(u, 'perihelion_precession_mercury.csv', 'orbit,angle_gr_yoshida,angle_newton_yoshida,angle_gr_dopri5')
  do i = 0, norb
    call csv_row(u, [real(i, dp), ang_gr(i), ang_nw(i), ang_dp(i)])
  end do
  call csv_close(u)

  ! Artificial speeds of light
  call csv_open(u, 'perihelion_precession_scaling.csv', 'c2,advance_yoshida,advance_exact,advance_first_order')
  do k = 1, nscale
    call perihelia(c2_scale(k), .true., 1, norb, 1000, ang, edum, hdum)
    call perihelia(c2_scale(k), .false., 1, norb, 1000, angn, edum, hdum)
    adv_s(k) = fit_slope(n, ang) - fit_slope(n, angn)
    ex_s(k) = exact_advance(c2_scale(k))
    call csv_row(u, [c2_scale(k), adv_s(k), ex_s(k), first_order(c2_scale(k))])
  end do
  call csv_close(u)

  ! The same at c~^2 = 1000 with half the step: Yoshida's error should drop by 2^4.
  call perihelia(c2_scale(2), .true., 1, norb, 2000, ang, edum, hdum)
  call perihelia(c2_scale(2), .false., 1, norb, 2000, angn, edum, hdum)
  adv_half = fit_slope(n, ang) - fit_slope(n, angn)
  order_ratio = (adv_s(2) - ex_s(2))/(adv_half - ex_s(2))

  exact_m = exact_advance(c2m)
  sec_y = adv_y*arcsec*orbits_per_century
  sec_d = adv_d*arcsec*orbits_per_century
  sec_1 = first_order(c2m)*arcsec*orbits_per_century

  call csv_open(ur, 'perihelion_precession_results.csv', 'name,value')
  call result_put(ur, 'c2_mercury', c2m)
  call result_put(ur, 'advance_scale_2_half_step', adv_half)
  call result_put(ur, 'order_ratio', order_ratio)
  call result_put(ur, 'advance_exact', exact_m)
  call result_put(ur, 'advance_first_order', first_order(c2m))
  call result_put(ur, 'advance_yoshida', adv_y)
  call result_put(ur, 'advance_dopri5', adv_d)
  call result_put(ur, 'newton_advance_yoshida', adv_yn)
  call result_put(ur, 'newton_advance_dopri5', adv_dn)
  call result_put(ur, 'arcsec_century_first_order', sec_1)
  call result_put(ur, 'arcsec_century_yoshida', sec_y)
  call result_put(ur, 'arcsec_century_dopri5', sec_d)
  do k = 1, 4
    call result_put(ur, 'energy_drift_'//achar(48 + k), ed(k))
    call result_put(ur, 'h_drift_'//achar(48 + k), hd(k))
  end do
  do k = 1, nscale
    call result_put(ur, 'advance_scale_'//achar(48 + k), adv_s(k))
    call result_put(ur, 'exact_scale_'//achar(48 + k), ex_s(k))
  end do
  call csv_close(ur)

  call check_rel('Mercury, Yoshida 4 (GR minus Newton): arcsec per century', sec_y, 42.98_dp, 1.0e-3_dp)
  call check_rel('Mercury, Dormand-Prince: arcsec per century', sec_d, 42.98_dp, 1.0e-3_dp)
  call check_rel('Mercury, Yoshida 4: advance per orbit against the exact elliptic value', adv_y, exact_m, 1.0e-6_dp)
  call check_rel('Mercury, Dormand-Prince: advance per orbit against the exact value', adv_d, exact_m, 1.0e-6_dp)
  do k = 2, nscale
    call check_rel('c^2 a/GM = '//trim(num(c2_scale(k)))//': advance / first-order formula', &
                   adv_s(k)/first_order(c2_scale(k)), 1.0_dp, 1.0e-2_dp)
  end do
  do k = 1, nscale
    call check_rel('c^2 a/GM = '//trim(num(c2_scale(k)))//': advance against the exact elliptic value', &
                   adv_s(k), ex_s(k), 1.0e-6_dp)
  end do
  call check_rel('c^2 a/GM = 1000: error with 1000 steps per orbit / with 2000', order_ratio, 16.0_dp, 0.05_dp)
  call check_below('Yoshida 4, Mercury: largest relative energy error', max(ed(1), ed(2)), 1.0e-8_dp)
  call check_below('Yoshida 4, Mercury: largest relative change of h', max(hd(1), hd(2)), 1.0e-12_dp)
  call check_summary('perihelion_precession')

contains

  function num(x) result(s)
    real(dp), intent(in) :: x
    character(len=12) :: s
    write (s, '(i0)') nint(x)
  end function num

end program perihelion_precession
