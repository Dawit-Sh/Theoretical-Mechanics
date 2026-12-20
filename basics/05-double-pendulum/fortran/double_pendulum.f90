!> Double pendulum (two point masses on light rods), from the Lagrangian.
!> No exact solution: the checks are energy conservation, RK4 against the adaptive
!> Dormand-Prince, and how fast two runs started 1e-9 apart separate. From the
!> original start (run A) they stay close; at high energy (run B) they separate
!> exponentially, which is chaos.
module double_pendulum_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: g = 9.81_dp
  real(dp), parameter :: m1 = 1.0_dp, m2 = 1.0_dp, l1 = 1.0_dp, l2 = 1.0_dp
contains
  !> State u = (theta1, omega1, theta2, omega2), angles from the downward vertical.
  subroutine rhs(t, u, dudt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: u(:)
    real(dp), intent(out) :: dudt(:)
    real(dp) :: d, den
    d = u(1) - u(3)
    den = 2*m1 + m2 - m2*cos(2*d)
    dudt(1) = u(2)
    dudt(3) = u(4)
    dudt(2) = (-g*(2*m1 + m2)*sin(u(1)) - m2*g*sin(u(1) - 2*u(3)) &
               - 2*sin(d)*m2*(u(4)**2*l2 + u(2)**2*l1*cos(d)))/(l1*den)
    dudt(4) = (2*sin(d)*(u(2)**2*l1*(m1 + m2) + g*(m1 + m2)*cos(u(1)) &
               + u(4)**2*l2*m2*cos(d)))/(l2*den)
  end subroutine rhs

  pure function energy(u) result(e)
    real(dp), intent(in) :: u(:)
    real(dp) :: e, t, v
    t = m1*(l1*u(2))**2/2 + m2*((l1*u(2))**2 + (l2*u(4))**2 &
        + 2*l1*l2*u(2)*u(4)*cos(u(1) - u(3)))/2
    v = -(m1 + m2)*g*l1*cos(u(1)) - m2*g*l2*cos(u(3))
    e = t + v
  end function energy
end module double_pendulum_model

program double_pendulum
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step, dopri5
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_below, check_above, check_summary
  use double_pendulum_model
  implicit none

  real(dp), parameter :: h = 1.0e-4_dp, tend = 20.0_dp, delta = 1.0e-9_dp
  integer, parameter :: every = 100
  ! Run A: the original start, both bobs a little past 1 rad. Run B: high energy.
  real(dp), parameter :: start_a(4) = [1.2_dp, 0.0_dp, 1.0_dp, 0.0_dp]
  real(dp), parameter :: start_b(4) = [2.1_dp, 0.0_dp, 2.1_dp, 0.0_dp]
  real(dp) :: u(4), w(4), ua(4), ub(4), t, tw, hw, e0, eb0, drift, drift_b, drift_dp, gap, sep_a, sep_b
  integer :: i, nsteps, ut, us, ur

  nsteps = nint(tend/h)

  ! Run A with RK4, the adaptive Dormand-Prince alongside, and a twin started delta away.
  u = start_a
  w = u
  ua = u + [delta, 0.0_dp, 0.0_dp, 0.0_dp]
  ! Run B and its twin.
  ub = start_b
  t = 0
  tw = 0
  hw = 1.0e-3_dp
  e0 = energy(u)
  eb0 = energy(ub)
  drift = 0
  drift_b = 0
  drift_dp = 0
  gap = 0
  call csv_open(ut, 'double_pendulum_rk4.csv', 't,theta1,omega1,theta2,omega2,E')
  call csv_open(us, 'double_pendulum_twins.csv', 't,separation_a,separation_b,theta1_b,theta2_b')
  call csv_row(ut, [t, u, e0])
  block
    real(dp) :: vb(4)
    vb = ub + [delta, 0.0_dp, 0.0_dp, 0.0_dp]
    call csv_row(us, [t, delta, delta, ub(1), ub(3)])
    do i = 1, nsteps
      call rk4_step(rhs, t, u, h)
      call rk4_step(rhs, t, ua, h)
      call rk4_step(rhs, t, ub, h)
      call rk4_step(rhs, t, vb, h)
      t = i*h
      drift = max(drift, abs((energy(u) - e0)/e0))
      drift_b = max(drift_b, abs((energy(ub) - eb0)/eb0))
      if (mod(i, every) == 0) then
        call csv_row(ut, [t, u, energy(u)])
        sep_a = maxval(abs(ua - u))
        sep_b = maxval(abs(vb - ub))
        call csv_row(us, [t, sep_a, sep_b, ub(1), ub(3)])
        ! The adaptive run, sampled at the same times, as a second opinion.
        call dopri5(rhs, tw, w, t, 1.0e-12_dp, 1.0e-12_dp, hw)
        drift_dp = max(drift_dp, abs((energy(w) - e0)/e0))
        gap = max(gap, maxval(abs(u - w)))
      end if
    end do
  end block
  call csv_close(ut)
  call csv_close(us)

  call csv_open(ur, 'double_pendulum_results.csv', 'name,value')
  call result_put(ur, 'energy_drift_rk4', drift)
  call result_put(ur, 'energy_drift_dopri5', drift_dp)
  call result_put(ur, 'energy_drift_b', drift_b)
  call result_put(ur, 'rk4_vs_dopri5_gap', gap)
  call result_put(ur, 'growth_a', sep_a/delta)
  call result_put(ur, 'growth_b', sep_b/delta)
  call result_put(ur, 'theta1_end', u(1))
  call csv_close(ur)

  call check_below('run A, RK4, largest relative energy change over 20 s', drift, 1.0e-9_dp)
  call check_below('run A, Dormand-Prince, largest relative energy change', drift_dp, 1.0e-9_dp)
  call check_below('run A, RK4 against Dormand-Prince over 20 s', gap, 1.0e-8_dp)
  call check_below('run B, RK4, largest relative energy change over 20 s', drift_b, 1.0e-8_dp)
  call check_below('run A, twins started 1e-9 apart: growth of the gap by t = 20 s', sep_a/delta, 1.0e3_dp)
  call check_above('run B, twins started 1e-9 apart: growth of the gap by t = 20 s', sep_b/delta, 1.0e6_dp)
  call check_summary('double_pendulum')
end program double_pendulum
