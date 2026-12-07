! Rider-Kothe vortex in a box: a disk is stretched into a thin filament by a
! reversing vortex and returns at t = T. phi is Neko's CDI phase field (scalar
! `s`); the compression normal comes from psi (scalar `psi`), built from phi at
! t = 0 and re-initialized every reinit.interval. The machinery is ../common/psi_cdi.f90; this file holds the
! geometry, the flow and the hooks. Configuration and results: README.md.
module user
  use neko
  use psi_cdi
  implicit none

  !> The plain disk, centre and radius of Zalesak's slotted one.
  real(kind=rp), parameter :: cx = 0.5_rp, cy = 0.75_rp, rad = 0.15_rp
  !> Period of the deformation; the flow reverses at T/2.
  real(kind=rp), parameter :: RK_T = 8.0_rp

  !> The flow's peak speed: u_max0 at t = 0, u_max at t_n.
  real(kind=rp) :: u_max = 1.0_rp, u_max0 = 1.0_rp
  logical :: reported = .false., vel_ready = .false.
  !> The spatial part of the velocity; each step rescales it by cos(pi t/T).
  type(field_t) :: u0, v0

contains

  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup => startup
    user%initialize => initialize
    user%preprocess => preprocess
    user%compute => compute
    user%source_term => source_term
    user%material_properties => material_properties
    user%initial_conditions => initial_conditions
  end subroutine user_setup

  subroutine startup(params)
    type(json_file), intent(inout) :: params

    call psi_cdi_read(params, .false., 2)
  end subroutine startup

  !> Signed distance to the disk, positive inside.
  pure function disk_distance(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d

    d = rad - sqrt((x - cx)**2 + (y - cy)**2)
  end function disk_distance

  !> The nearest of the nine periodic images on [0,1]^2: the plane distance
  !> jumps across the y = 0/1 seam, 0.10 from the disk.
  pure function disk_distance_periodic(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d, cand
    integer :: ix, iy

    d = disk_distance(x, y)
    do ix = -1, 1
      do iy = -1, 1
        cand = disk_distance(x + real(ix, rp), y + real(iy, rp))
        if (abs(cand) .lt. abs(d)) d = cand
      end do
    end do
  end function disk_distance_periodic

  !> Build psi from phi before the first step; psi is zero until here.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time

    if (cfg%reinitialize) call psi_build(neko_user_access%case%fluid%c_Xh)
  end subroutine initialize

  !> u = sin^2(pi x) sin(2 pi y) cos(pi t/T), v = -sin(2 pi x) sin^2(pi y)
  !> cos(pi t/T), at t_n = time%tlag(1): the scalar step extrapolates
  !> F(u(t_n), s^n) to t_{n+1}. case.fluid.freeze keeps the solver off it.
  subroutine preprocess(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u, v
    type(coef_t), pointer :: coef
    integer :: i, n
    real(kind=rp) :: x, y, tfac, tmp(1)

    coef => neko_user_access%case%fluid%c_Xh
    u => neko_registry%get_field("u")
    v => neko_registry%get_field("v")
    n = u%size()

    if (.not. vel_ready) then
      call u0%init(coef%dof)
      call v0%init(coef%dof)
      tmp = 0.0_rp
      do i = 1, n
        x = u%dof%x(i,1,1,1)
        y = u%dof%y(i,1,1,1)
        u0%x(i,1,1,1) = sin(pi*x)**2 * sin(2.0_rp*pi*y)
        v0%x(i,1,1,1) = -sin(2.0_rp*pi*x) * sin(pi*y)**2
        tmp(1) = max(tmp(1), sqrt(u0%x(i,1,1,1)**2 + v0%x(i,1,1,1)**2))
      end do
      u_max0 = glmax(tmp, 1)
      call to_device(u0, n)
      call to_device(v0, n)
      vel_ready = .true.
    end if

    tfac = cos(pi*time%tlag(1)/RK_T)
    call field_cmult2(u, u0, tfac, n)
    call field_cmult2(v, v0, tfac, n)
    u_max = abs(tfac)*u_max0

    ! |cos| <= 1: the peak speed is at t = 0, so the first step's report holds.
    if (.not. reported) then
      call report_resolution("Rider-Kothe vortex, CDI with a transported normal", &
           coef%dof, time%dt, u_max)
      reported = .true.
    end if
  end subroutine preprocess

  subroutine compute(time)
    type(time_state_t), intent(in) :: time

    call cdi_compute(time)
  end subroutine compute

  subroutine source_term(scheme_name, rhs, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time

    call cdi_source_term(scheme_name, rhs, time, u_max)
  end subroutine source_term

  !> The diffusion is implicit, at time%t = t_{n+1}; the compression is
  !> explicit at t_n. Both scale with |cos(pi t/T)|, so the equilibrium width
  !> holds.
  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call cdi_material_properties(scheme_name, properties, u_max0, &
         abs(cos(pi*time%t/RK_T)))
  end subroutine material_properties

  !> phi from the plane distance. psi is left at zero for psi_build when
  !> re-initializing (no analytic distance is evaluated then), else it is the
  !> periodic distance.
  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: f
    integer :: i

    if (scheme_name .ne. 's' .and. scheme_name .ne. 'psi') return
    f => fields%items(1)%ptr

    if (scheme_name .eq. 'psi') then
      if (cfg%reinitialize) then
        do i = 1, f%dof%size()
          f%x(i,1,1,1) = 0.0_rp
        end do
      else
        do i = 1, f%dof%size()
          f%x(i,1,1,1) = disk_distance_periodic(f%dof%x(i,1,1,1), &
               f%dof%y(i,1,1,1))
        end do
      end if
    else
      do i = 1, f%dof%size()
        f%x(i,1,1,1) = 0.5_rp*(1.0_rp + tanh( &
             disk_distance(f%dof%x(i,1,1,1), f%dof%y(i,1,1,1))/(2.0_rp*cfg%eps)))
      end do
    end if

    if ((NEKO_BCKND_DEVICE .eq. 1) .or. (NEKO_BCKND_HIP .eq. 1) &
         .or. (NEKO_BCKND_OPENCL .eq. 1)) then
      call device_memcpy(f%x, f%x_d, f%dof%size(), HOST_TO_DEVICE, sync = .true.)
    end if
  end subroutine initial_conditions

end module user
