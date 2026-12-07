! Zalesak's slotted disk in solid-body rotation, with Neko's CDI compression
! normal taken from a transported signed distance psi. The machinery is ../common/psi_cdi.f90; this file holds
! the geometry, the flow and the hooks. Configuration and results: README.md.
module user
  use neko
  use psi_cdi
  implicit none

  !> The slotted disk.
  real(kind=rp), parameter :: cx = 0.5_rp, cy = 0.75_rp, rad = 0.15_rp
  real(kind=rp), parameter :: slot_halfwidth = 0.025_rp, slot_top = 0.85_rp

  !> The flow's peak speed, measured on the first step.
  real(kind=rp) :: u_max = pi/sqrt(2.0_rp)
  logical :: reported = .false., vel_ready = .false.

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

  !> Signed distance to the slotted disk, positive inside.
  pure function slot_distance(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d, d0, d1, d2

    d0 = sqrt((x - cx)**2 + (y - cy)**2) - rad
    d1 = slot_halfwidth - abs(x - cx)
    d2 = slot_top - y
    d = -max(d0, min(d1, d2))
  end function slot_distance

  !> The nearest of the nine periodic images on [0,1]^2: a transported psi
  !> cannot carry the plane distance's jump across the seam.
  pure function slot_distance_periodic(x, y) result(d)
    real(kind=rp), intent(in) :: x, y
    real(kind=rp) :: d, cand
    integer :: ix, iy

    d = slot_distance(x, y)
    do ix = -1, 1
      do iy = -1, 1
        cand = slot_distance(x + real(ix, rp), y + real(iy, rp))
        if (abs(cand) .lt. abs(d)) d = cand
      end do
    end do
  end function slot_distance_periodic

  !> Build psi from phi before the first step; psi is zero until here.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time

    if (cfg%reinitialize) call psi_build(neko_user_access%case%fluid%c_Xh)
  end subroutine initialize

  !> Solid-body rotation, set once before step 1;
  !> case.fluid.freeze keeps the solver off it.
  subroutine preprocess(time)
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: u, v
    type(coef_t), pointer :: coef
    integer :: i
    real(kind=rp) :: x, y, u_tmp(1)

    coef => neko_user_access%case%fluid%c_Xh

    if (.not. vel_ready) then
      u => neko_registry%get_field("u")
      v => neko_registry%get_field("v")
      u_tmp = 0.0_rp
      do i = 1, u%size()
        x = u%dof%x(i,1,1,1)
        y = u%dof%y(i,1,1,1)
        u%x(i,1,1,1) = pi*(0.5_rp - y)
        v%x(i,1,1,1) = pi*(x - 0.5_rp)
        u_tmp(1) = max(u_tmp(1), sqrt(u%x(i,1,1,1)**2 + v%x(i,1,1,1)**2))
      end do
      u_max = glmax(u_tmp, 1)
      call to_device(u, u%size())
      call to_device(v, v%size())
      vel_ready = .true.
    end if

    if (.not. reported) then
      call report_resolution("Zalesak disk, CDI with a transported normal", &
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

  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time

    call cdi_material_properties(scheme_name, properties, u_max, 1.0_rp)
  end subroutine material_properties

  !> phi from the distance; psi zero for psi_build when re-initializing, else
  !> the periodic distance.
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
          f%x(i,1,1,1) = slot_distance_periodic(f%dof%x(i,1,1,1), &
               f%dof%y(i,1,1,1))
        end do
      end if
    else
      do i = 1, f%dof%size()
        f%x(i,1,1,1) = 0.5_rp*(1.0_rp + tanh( &
             slot_distance(f%dof%x(i,1,1,1), f%dof%y(i,1,1,1))/(2.0_rp*cfg%eps)))
      end do
    end if

    if ((NEKO_BCKND_DEVICE .eq. 1) .or. (NEKO_BCKND_HIP .eq. 1) &
         .or. (NEKO_BCKND_OPENCL .eq. 1)) then
      call device_memcpy(f%x, f%x_d, f%dof%size(), HOST_TO_DEVICE, sync = .true.)
    end if
  end subroutine initial_conditions

end module user
