!> The three-body figure-eight (Moore 1993; Chenciner and Montgomery 2000).
!> Three equal masses (G = m = 1) chase each other round one figure-eight curve.
!> Integrated with Yoshida's 4th order method (fixed step) and with the adaptive
!> Dormand-Prince, and checked for return after one period, conservation of
!> energy, momentum and angular momentum, and the period itself.
module figure_eight_model
  use mech_kinds, only: dp
  use mech_integrators, only: dopri5
  implicit none
  real(dp), parameter :: period = 6.32591398_dp
  ! positions (x1, y1, x2, y2, x3, y3) and velocities at t = 0
  real(dp), parameter :: q0(6) = [0.97000436_dp, -0.24308753_dp, -0.97000436_dp, 0.24308753_dp, &
                                   0.0_dp, 0.0_dp]
  real(dp), parameter :: v3(2) = [-0.93240737_dp, -0.86473146_dp]
  real(dp), parameter :: v0(6) = [-v3(1)/2, -v3(2)/2, -v3(1)/2, -v3(2)/2, v3(1), v3(2)]
contains

  !> Gravitational accelerations of the three bodies.
  subroutine accel(q, a)
    real(dp), intent(in) :: q(:)
    real(dp), intent(out) :: a(:)
    real(dp) :: dx, dy, r3
    integer :: i, j
    a = 0
    do i = 1, 3
      do j = 1, 3
        if (i == j) cycle
        dx = q(2*j - 1) - q(2*i - 1)
        dy = q(2*j) - q(2*i)
        r3 = sqrt(dx**2 + dy**2)**3
        a(2*i - 1) = a(2*i - 1) + dx/r3
        a(2*i) = a(2*i) + dy/r3
      end do
    end do
  end subroutine accel

  !> First-order form for Dormand-Prince: u = (q, v).
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    dudt(1:6) = u(7:12)
    call accel(u(1:6), dudt(7:12))
  end subroutine rhs

  pure function energy(q, v) result(e)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: e
    integer :: i, j
    e = sum(v**2)/2
    do i = 1, 2
      do j = i + 1, 3
        e = e - 1/sqrt((q(2*i - 1) - q(2*j - 1))**2 + (q(2*i) - q(2*j))**2)
      end do
    end do
  end function energy

  pure function ang_mom(q, v) result(l)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: l
    integer :: i
    l = 0
    do i = 1, 3
      l = l + q(2*i - 1)*v(2*i) - q(2*i)*v(2*i - 1)
    end do
  end function ang_mom

  !> Distance in phase space between u and the starting point.
  pure function gap(q, v) result(d)
    real(dp), intent(in) :: q(:), v(:)
    real(dp) :: d
    d = sqrt(sum((q - q0)**2) + sum((v - v0)**2))
  end function gap

  !> Phase-space distance from the start after integrating to time t (Dormand-Prince).
  function gap_at(t) result(d)
    real(dp), intent(in) :: t
    real(dp) :: d, u(12), s, h
    u = [q0, v0]
    s = 0
    h = 1.0e-3_dp
    call dopri5(rhs, s, u, t, 1.0e-13_dp, 1.0e-13_dp, h)
    d = gap(u(1:6), u(7:12))
  end function gap_at

end module figure_eight_model

program figure_eight
  use mech_kinds, only: dp
  use mech_integrators, only: dopri5
  use mech_integrators, only: yoshida4_step, dopri5
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_abs, check_below, check_summary
  use figure_eight_model
  implicit none

  integer, parameter :: nper = 2100, nrun = 10
  real(dp) :: q(6), v(6), u(12), h, t, s, hd, e0, de, de_early, de_late, gap1, gap10, gapd, pmax, lmax
  real(dp) :: ta, tb, tc, td, fc, fd, t_best
  integer :: i, ut, ur

  h = period/nper
  q = q0
  v = v0
  e0 = energy(q, v)
  de = 0
  de_early = 0
  de_late = 0
  pmax = 0
  lmax = 0
  call csv_open(ut, 'figure_eight_yoshida.csv', 't,x1,y1,x2,y2,x3,y3,E')
  call csv_row(ut, [0.0_dp, q, e0])
  do i = 1, nrun*nper
    call yoshida4_step(accel, q, v, h)
    t = i*h
    de = max(de, abs(energy(q, v) - e0)/abs(e0))
    if (i <= nrun*nper/2) then
      de_early = de
    else
      de_late = max(de_late, abs(energy(q, v) - e0)/abs(e0))
    end if
    pmax = max(pmax, abs(v(1) + v(3) + v(5)), abs(v(2) + v(4) + v(6)))
    lmax = max(lmax, abs(ang_mom(q, v)))
    if (i <= nper .and. mod(i, 10) == 0) call csv_row(ut, [t, q, energy(q, v)])
    if (i == nper) gap1 = gap(q, v)
  end do
  gap10 = gap(q, v)
  call csv_close(ut)

  ! Dormand-Prince, one period
  u = [q0, v0]
  s = 0
  hd = 1.0e-3_dp
  call dopri5(rhs, s, u, period, 1.0e-13_dp, 1.0e-13_dp, hd)
  gapd = gap(u(1:6), u(7:12))

  ! The time of closest return near T, by golden-section search on the
  ! phase-space distance (each trial is a fresh Dormand-Prince run).
  ta = period - 1.0e-4_dp
  tb = period + 1.0e-4_dp
  tc = tb - (tb - ta)*0.6180339887498949_dp
  td = ta + (tb - ta)*0.6180339887498949_dp
  fc = gap_at(tc)
  fd = gap_at(td)
  do i = 1, 60
    if (fc < fd) then
      tb = td
      td = tc
      fd = fc
      tc = tb - (tb - ta)*0.6180339887498949_dp
      fc = gap_at(tc)
    else
      ta = tc
      tc = td
      fc = fd
      td = ta + (tb - ta)*0.6180339887498949_dp
      fd = gap_at(td)
    end if
    if (tb - ta < 1.0e-11_dp) exit
  end do
  t_best = (ta + tb)/2

  call csv_open(ur, 'figure_eight_results.csv', 'name,value')
  call result_put(ur, 'energy0', e0)
  call result_put(ur, 'gap_one_period_yoshida', gap1)
  call result_put(ur, 'gap_ten_periods_yoshida', gap10)
  call result_put(ur, 'gap_one_period_dopri5', gapd)
  call result_put(ur, 'energy_drift_yoshida', de)
  call result_put(ur, 'energy_err_first_five', de_early)
  call result_put(ur, 'energy_err_last_five', de_late)
  call result_put(ur, 'momentum_max', pmax)
  call result_put(ur, 'angmom_max', lmax)
  call result_put(ur, 'closest_return_time', t_best)
  call result_put(ur, 'closest_return_gap', gap_at(t_best))
  call csv_close(ur)

  call check_below('Yoshida 4: back at the start after one period', gap1, 1.0e-6_dp)
  call check_below('Dormand-Prince: back at the start after one period', gapd, 1.0e-6_dp)
  call check_below('Yoshida 4: back at the start after ten periods', gap10, 1.0e-5_dp)
  ! Yoshida 4 has an energy error of order h^4 = (T/2100)^4 = 1e-10 that oscillates
  ! but does not grow: same peak in periods 6 to 10 as in periods 1 to 5.
  call check_below('Yoshida 4: largest relative energy change, ten periods', de, 1.0e-9_dp)
  call check_below('Yoshida 4: energy error, last five periods / first five', de_late/de_early, 1.5_dp)
  call check_below('total momentum stays zero', pmax, 1.0e-13_dp)
  call check_below('total angular momentum stays zero', lmax, 1.0e-13_dp)
  call check_abs('time of closest return against T = 6.32591398', t_best, period, 1.0e-7_dp)
  call check_summary('figure_eight')
end program figure_eight
