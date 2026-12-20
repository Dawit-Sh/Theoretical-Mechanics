!> Torque-free rigid body, Euler's equations in the principal-axis frame.
!> Checked against the two things that must stay constant: the kinetic energy
!> and the size of the angular momentum.
module rigid_body_rotation_model
  use mech_kinds, only: dp
  implicit none
  real(dp), parameter :: i1 = 2.0_dp, i2 = 1.0_dp, i3 = 0.7_dp
contains
  subroutine rhs(t, w, dwdt)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: w(:)
    real(dp), intent(out) :: dwdt(:)
    dwdt(1) = (i2 - i3)/i1*w(2)*w(3)
    dwdt(2) = (i3 - i1)/i2*w(3)*w(1)
    dwdt(3) = (i1 - i2)/i3*w(1)*w(2)
  end subroutine rhs

  pure function kinetic(w) result(e)
    real(dp), intent(in) :: w(:)
    real(dp) :: e
    e = (i1*w(1)**2 + i2*w(2)**2 + i3*w(3)**2)/2
  end function kinetic

  pure function lsize(w) result(l)
    real(dp), intent(in) :: w(:)
    real(dp) :: l
    l = sqrt((i1*w(1))**2 + (i2*w(2))**2 + (i3*w(3))**2)
  end function lsize
end module rigid_body_rotation_model

program rigid_body_rotation
  use mech_kinds, only: dp
  use mech_integrators, only: rk4_step, dopri5
  use mech_io, only: csv_open, csv_row, csv_close, result_put
  use mech_check, only: check_below, check_summary
  use rigid_body_rotation_model
  implicit none

  real(dp), parameter :: h = 1.0e-3_dp, tend = 40.0_dp
  integer, parameter :: every = 20
  real(dp) :: w(3), v(3), t, tv, hv, e0, l0, de, dl, de_dp, dl_dp
  integer :: i, nsteps, ut, ur

  nsteps = nint(tend/h)
  w = [0.1_dp, 1.0_dp, 2.5_dp]
  v = w
  t = 0
  tv = 0
  hv = 1.0e-3_dp
  e0 = kinetic(w)
  l0 = lsize(w)
  de = 0
  dl = 0
  de_dp = 0
  dl_dp = 0
  call csv_open(ut, 'rigid_body_rotation_rk4.csv', 't,w1,w2,w3,T,L')
  call csv_row(ut, [t, w, e0, l0])
  do i = 1, nsteps
    call rk4_step(rhs, t, w, h)
    t = i*h
    de = max(de, abs(kinetic(w) - e0)/e0)
    dl = max(dl, abs(lsize(w) - l0)/l0)
    if (mod(i, every) == 0) then
      call csv_row(ut, [t, w, kinetic(w), lsize(w)])
      call dopri5(rhs, tv, v, t, 1.0e-12_dp, 1.0e-12_dp, hv)
      de_dp = max(de_dp, abs(kinetic(v) - e0)/e0)
      dl_dp = max(dl_dp, abs(lsize(v) - l0)/l0)
    end if
  end do
  call csv_close(ut)

  call csv_open(ur, 'rigid_body_rotation_results.csv', 'name,value')
  call result_put(ur, 'energy_drift', de)
  call result_put(ur, 'l_drift', dl)
  call result_put(ur, 'energy_drift_dopri5', de_dp)
  call result_put(ur, 'l_drift_dopri5', dl_dp)
  call result_put(ur, 'w1_end', w(1))
  call result_put(ur, 'w2_end', w(2))
  call result_put(ur, 'w3_end', w(3))
  call result_put(ur, 'rk4_vs_dopri5', maxval(abs(w - v)))
  call csv_close(ur)

  call check_below('RK4, largest relative change in kinetic energy', de, 1.0e-10_dp)
  call check_below('RK4, largest relative change in the size of L', dl, 1.0e-10_dp)
  call check_below('Dormand-Prince, largest relative change in kinetic energy', de_dp, 1.0e-10_dp)
  call check_below('Dormand-Prince, largest relative change in the size of L', dl_dp, 1.0e-10_dp)
  call check_below('RK4 against Dormand-Prince at t = 40 s', maxval(abs(w - v)), 1.0e-8_dp)
  call check_summary('rigid_body_rotation')
end program rigid_body_rotation
