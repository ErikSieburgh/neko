! The redistancing equation alone, relaxing a skewed initial condition toward
! the exact signed distance to two intersecting circles. No flow, no phase
! field: the Neko scalar `psi`. The relaxation is ../common/psi_cdi.f90's
! redistance, with the sign guard against sgn psi_0. The analytic distance is
! the error reference and, skewed, the problem's given initial condition. Configuration and results: README.md.
module user
  use neko
  use psi_cdi
  implicit none

  !> Two circles of radius r at (+-a, 0) on [-2, 2]^2.
  real(kind=rp), parameter :: circ_r = 1.0_rp, circ_a = 0.7_rp
  !> Log the error every this many pseudo steps.
  integer, parameter :: REPORT_EVERY = 500

  type(field_t) :: psie_f
  real(kind=rp) :: den_signed = 0.0_rp, slab_dz = 1.0_rp
  type(coef_t), pointer :: coef_p => null()

contains

  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup => startup
    user%initialize => initialize
    user%material_properties => material_properties
    user%initial_conditions => initial_conditions
  end subroutine user_setup

  subroutine startup(params)
    type(json_file), intent(inout) :: params

    call psi_cdi_read(params, .true., 2)
  end subroutine startup

  !> The exact signed distance to the union of the two circles, negative
  !> inside. The first branch clamps to an intersection corner
  !> (0, +-sqrt(r^2 - a^2)) where the radial projection onto both circles lands
  !> inside the other; (a-x) >= (a/r) d1 avoids a division at d1 = 0.
  pure function circle_distance(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d, d1, d2, hc

    d1 = sqrt((x - circ_a)**2 + y**2)
    d2 = sqrt((x + circ_a)**2 + y**2)
    hc = sqrt(circ_r**2 - circ_a**2)
    if ((circ_a - x) .ge. (circ_a/circ_r)*d1 .and. &
         (circ_a + x) .ge. (circ_a/circ_r)*d2) then
      d = -min(sqrt(x**2 + (y - hc)**2), sqrt(x**2 + (y + hc)**2))
    else
      d = min(d1, d2) - circ_r
    end if
  end function circle_distance

  !> The initial condition: the distance times a factor >= 0.1, which keeps the
  !> zero contour where the exact solution has it.
  pure function skewed_ic(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d

    d = circle_distance(x, y)
    d = ((x - 1.0_rp)**2 + (y - 1.0_rp)**2 + 0.1_rp)*d
  end function skewed_ic

  !> psi_e on the nodes and int psi_e, the error's denominator.
  subroutine ensure_psie(coef)
    type(coef_t), intent(inout) :: coef
    integer :: i, n
    real(kind=rp) :: loc(1)

    n = coef%dof%size()
    call ensure_bmass_field(coef)
    call psie_f%init(coef%dof)
    do i = 1, n
      psie_f%x(i,1,1,1) = circle_distance(coef%dof%x%x(i,1,1,1), &
           coef%dof%y%x(i,1,1,1))
    end do
    call to_device(psie_f, n)

    loc(1) = maxval(coef%dof%z%x)
    slab_dz = glmax(loc, 1)
    loc(1) = minval(coef%dof%z%x)
    slab_dz = slab_dz - glmin(loc, 1)
    den_signed = field_glsc2(psie_f, bmass_f, n)/slab_dz
  end subroutine ensure_psie

  !> The exact distance at five hand-derived points and its integral.
  subroutine report_exact()
    character(len=LOG_SIZE) :: mess

    call neko_log%section("exact distance check -- expected in brackets")
    write(mess, '(A,F10.6,A)') "  psi_e( 0.0, 0.0) = ", &
         circle_distance(0.0_rp, 0.0_rp), "  [-0.714143]"
    call neko_log%message(mess)
    write(mess, '(A,F10.6,A)') "  psi_e( 0.0, 0.5) = ", &
         circle_distance(0.0_rp, 0.5_rp), "  [-0.214143]"
    call neko_log%message(mess)
    write(mess, '(A,F10.6,A)') "  psi_e( 1.0, 0.0) = ", &
         circle_distance(1.0_rp, 0.0_rp), "  [-0.700000]"
    call neko_log%message(mess)
    write(mess, '(A,F10.6,A)') "  psi_e(-1.2, 0.0) = ", &
         circle_distance(-1.2_rp, 0.0_rp), "  [-0.500000]"
    call neko_log%message(mess)
    write(mess, '(A,F10.6,A)') "  psi_e( 0.0, 1.5) = ", &
         circle_distance(0.0_rp, 1.5_rp), "  [ 0.655295]"
    call neko_log%message(mess)
    write(mess, '(A,F10.6,A)') "  int psi_e        = ", den_signed, &
         "  [ 3.419114]"
    call neko_log%message(mess)
    call neko_log%end_section()
  end subroutine report_exact

  !> E_r = int|psi - psi_e| / int psi_e (signed denominator), and psi's range.
  subroutine error_report(coef, tau)
    type(coef_t), intent(inout) :: coef
    real(kind=rp), intent(in) :: tau
    type(field_t), pointer :: psifld, d, w
    integer :: ind(2), n, nb
    real(kind=rp) :: num, gmin, gmean, gmax
    character(len=LOG_SIZE) :: mess

    psifld => neko_registry%get_field('psi')
    n = psifld%size()
    call neko_scratch_registry%request_field(d, ind(1), .false.)
    call neko_scratch_registry%request_field(w, ind(2), .false.)
    call field_copy(d, psifld, n)
    call field_sub2(d, psie_f, n)
    call field_col3(w, d, d, n)
    call field_sqrt(w, n)
    num = field_glsc2(w, bmass_f, n)/slab_dz
    call neko_scratch_registry%relinquish_field(ind)
    call band_grad_stats(coef, gmin, gmean, gmax, nb, all_nodes = .true.)

    write(mess, '(A,F8.4,A,E12.5,A,E12.5)') "  E_r tau=", tau, "  num=", num, &
         "  E_r=", num/den_signed
    call neko_log%message(mess)
    write(mess, '(A,2(E12.5))') "    psi range :", field_glmin(psifld, n), &
         field_glmax(psifld, n)
    call neko_log%message(mess)
    write(mess, '(A,3(E11.4))') "    |grad psi|:", gmin, gmean, gmax
    call neko_log%message(mess)
  end subroutine error_report

  subroutine report_step(it)
    integer, intent(in) :: it

    if (mod(it, REPORT_EVERY) .eq. 0) call error_report(coef_p, real(it, rp)*cfg%dtau)
  end subroutine report_step

  !> The whole case: redistancing.tau_end of redistancing from psi_0, guarded against
  !> sgn psi_0, before the time loop. The case runs one time step; the only frame
  !> written is the t = 0 one, which holds psi at tau_end.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time
    type(coef_t), pointer :: coef
    type(field_t), pointer :: psifld
    type(field_t) :: sgn0
    integer :: i, n, nsteps

    coef => neko_user_access%case%fluid%c_Xh
    coef_p => coef
    psifld => neko_registry%get_field('psi')
    n = psifld%size()
    call measure_mesh(coef%dof)
    nsteps = ceiling(cfg%tau_end/cfg%dtau - 1.0e-9_rp)

    call ensure_psie(coef)
    call neko_log%section("redistancing around two circles")
    call logval("H (element edge)  : ", mesh_helem)
    call logval("H/N               : ", mesh_hn)
    call logval("h_gll_min         : ", mesh_hgll)
    call logval("redist sign width : ", cfg%sign_width)
    call logval("redist dtau       : ", cfg%dtau)
    call logval("redist tau_end    : ", cfg%tau_end)
    call neko_log%end_section()
    call report_exact()

    call redist_init(coef)
    call sgn0%init(coef%dof)
    call to_host(psifld, n)
    do i = 1, n
      sgn0%x(i,1,1,1) = sign(1.0_rp, psifld%x(i,1,1,1))
    end do

    call neko_log%section("redistancing")
    call error_report(coef, 0.0_rp)
    call redistance(coef, psifld, sgn0, nsteps, report_step)
    call error_report(coef, cfg%tau_end)
    call neko_log%end_section()
    call sgn0%free()
  end subroutine initialize

  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call cdi_material_properties(scheme_name, properties, 1.0_rp, 1.0_rp)
  end subroutine material_properties

  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: f
    integer :: i

    if (scheme_name .ne. 'psi') return
    f => fields%items(1)%ptr
    do i = 1, f%dof%size()
      f%x(i,1,1,1) = skewed_ic(f%dof%x%x(i,1,1,1), f%dof%y%x(i,1,1,1))
    end do
    if ((NEKO_BCKND_DEVICE .eq. 1) .or. (NEKO_BCKND_HIP .eq. 1) &
         .or. (NEKO_BCKND_OPENCL .eq. 1)) then
      call device_memcpy(f%x, f%x_d, f%dof%size(), HOST_TO_DEVICE, sync = .true.)
    end if
  end subroutine initial_conditions

end module user
