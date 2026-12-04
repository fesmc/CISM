program cism_api_test

  ! Drives CISM through cism_api as a host model would, for the comparison with cism_driver
  !  (tests/cism_api/run_tests.sh):
  !
  !   cism_api_test run  <config> <input.nc>   <t_stop> [restart.nc]
  !       initial fields from <input.nc>, given in memory (the config has no [CF input]);
  !       runs to t_stop one time step per cism_run, writing CISM's output after each step
  !       as cism_driver does; writes a restart file at t_stop if asked.
  !   cism_api_test cont <config> <restart.nc> <t_stop>
  !       continues from a restart file to t_stop.
  !   cism_api_test reinit <config> <input.nc> <t_stop> <restart.nc> <t_restart>
  !       as run, and at t_restart writes <restart.nc>, ends the instance and starts it
  !       again from that file in the same process (cism_end, cism_init(restart_file)).
  !   cism_api_test write <config> <input.nc> <t_stop> <restart.nc> <t_write>
  !       as runbc, and at t_write writes <restart.nc> and goes on (writing a restart file must
  !       not change the instance).
  !   cism_api_test after <config> <restart.nc> <t_stop> <input.nc>
  !       as cont, after an instance started from <input.nc> and ended in the same process
  !       (a host that starts cold, then restores a restart file): the results must not change.
  !   cism_api_test runbc <config> <input.nc> <t_stop> [restart.nc]
  !       as run, and before each cism_run sets the forcing and the bed from the input
  !       fields (cism_set_forcing, cism_set_bed with eus = 0), as a host does: the results
  !       must not change. Prints the mass budget of each step from cism_get_state and
  !       cism_get_fluxes.
  !   cism_api_test contbc <config> <restart.nc> <t_stop> <input.nc>
  !       as cont, with the forcing and the bed set before each cism_run as in runbc.
  !   runbc and contbc: environment CISM_API_TEST_TREND = "d dz" changes the forcing with the time t
  !       of the step's start: smb and bmlt_float times (1 + d t), artm + 10 d t, topg + dz t.
  !
  ! The input file holds x1, y1 and (time, y1, x1) fields; those of glissade_input_type that
  !  are present are read (thk, topg, artm, smb, bheatflx, bmlt_float).

  use netcdf
  use glimmer_global, only: dp
  use cism_api

  implicit none

  type(cism_t) :: cism
  character(len=512) :: mode, config, file, restart_out, arg
  real(dp) :: t_stop, t, t_restart, f
  logical  :: bc
  integer  :: k_status
  real(dp) :: d = 0.0_dp, dz = 0.0_dp     ! runbc, contbc: forcing trends (env CISM_API_TEST_TREND = "d dz")
  real(dp), allocatable :: x1(:), y1(:), thk(:,:), topg(:,:), artm(:,:), smb(:,:), bheatflx(:,:), bmlt_float(:,:)
  real(dp), allocatable :: h(:,:), dhdt(:,:), f_smb(:,:), f_bmb(:,:), f_calv(:,:), f_rem(:,:), f_lat(:,:)

  call get_command_argument(1, mode)
  call get_command_argument(2, config)
  call get_command_argument(3, file)
  call get_command_argument(4, arg)
  read(arg,*) t_stop
  restart_out = ''
  if (command_argument_count() >= 5 .and. trim(mode) /= 'after' .and. trim(mode) /= 'contbc') &
       call get_command_argument(5, restart_out)
  bc = trim(mode) == 'runbc' .or. trim(mode) == 'contbc' .or. trim(mode) == 'write'
  call get_environment_variable('CISM_API_TEST_TREND', arg, status=k_status)
  if (k_status == 0) read(arg,*) d, dz
  t_restart = -1.0_dp
  if (trim(mode) == 'reinit' .or. trim(mode) == 'write') then
     call get_command_argument(6, arg)
     read(arg,*) t_restart
  endif

  call cism_process_init(log_file=trim(config)//'.log')

  select case (trim(mode))
  case ('run', 'runbc', 'reinit', 'write')
     call read_input(trim(file))
     call cism_init(cism, trim(config), time=0.0_dp, x1=x1, y1=y1, topg=topg, thck=thk, &
                    artm=artm, smb=smb, bheatflx=bheatflx)
  case ('cont')
     call cism_init(cism, trim(config), time=0.0_dp, restart_file=trim(file))
  case ('contbc')
     call get_command_argument(5, arg)
     call read_input(trim(arg))
     call cism_init(cism, trim(config), time=0.0_dp, restart_file=trim(file))
  case ('after')
     call get_command_argument(5, arg)
     call read_input(trim(arg))
     call cism_init(cism, trim(config), time=0.0_dp, x1=x1, y1=y1, topg=topg, thck=thk, &
                    artm=artm, smb=smb, bheatflx=bheatflx)
     call cism_end(cism)
     call cism_init(cism, trim(config), time=0.0_dp, restart_file=trim(file))
  case default
     stop 'mode: run, runbc, reinit, write, cont, contbc or after'
  end select

  if (trim(mode) /= 'cont' .and. trim(mode) /= 'after' .and. trim(mode) /= 'contbc') call cism_write_output(cism)     ! as cism_driver at initialisation
  allocate(h(cism%nx, cism%ny))
  allocate(dhdt, f_smb, f_bmb, f_calv, f_rem, f_lat, mold=h)

  do while (cism%time + 1.d-3*cism%tinc < t_stop)
     t = cism%time + cism%tinc
     if (bc) then
        ! the input fields, changed with time as a host's forcing (dz m/yr of bed, d per yr of smb, artm)
        f = 1.0_dp + d*cism%time
        if (allocated(smb))        call cism_set_forcing(cism, smb=smb*f)
        if (allocated(artm))       call cism_set_forcing(cism, artm=artm + 10.0_dp*d*cism%time)
        if (allocated(bheatflx))   call cism_set_forcing(cism, bheatflx=bheatflx)
        if (allocated(bmlt_float)) call cism_set_forcing(cism, bmlt_float=bmlt_float*f)
        call cism_set_bed(cism, topg=topg + dz*cism%time, eus=0.0_dp)
     endif
     call cism_run(cism, t)
     call cism_write_output(cism)
     if (bc) then
        call cism_get_state(cism, thck=h)
        call cism_get_fluxes(cism, dthck_dt=dhdt, smb=f_smb, bmb=f_bmb, calving=f_calv, removal=f_rem, &
                             latmelt=f_lat)
        write(*,'(a,f8.2,a,es12.4,a,es12.4,a,es12.4)') ' budget t =', cism%time, &
             '  volume (m3) =', sum(h)*cism%dx*cism%dy, '  sum dthck_dt (m/yr) =', sum(dhdt), &
             '  residual =', sum(dhdt - (f_smb - f_bmb - f_calv - f_rem - f_lat))
     endif
     if (trim(mode) == 'reinit' .and. abs(cism%time - t_restart) < 1.d-3*cism%tinc) then
        call cism_write_restart(cism, trim(restart_out))
        call cism_end(cism)
        call cism_init(cism, trim(config), time=0.0_dp, restart_file=trim(restart_out))
     endif
     if (trim(mode) == 'write' .and. abs(cism%time - t_restart) < 1.d-3*cism%tinc) &
          call cism_write_restart(cism, trim(restart_out))
  enddo

  if (len_trim(restart_out) > 0 .and. trim(mode) /= 'reinit' .and. trim(mode) /= 'write') &
       call cism_write_restart(cism, trim(restart_out))

  call cism_end(cism)
  call cism_process_end()

contains

  subroutine read_input(fname)
    character(len=*), intent(in) :: fname
    integer :: nc, nx, ny, id
    call check(nf90_open(fname, NF90_NOWRITE, nc))
    call check(nf90_inq_dimid(nc, 'x1', id)); call check(nf90_inquire_dimension(nc, id, len=nx))
    call check(nf90_inq_dimid(nc, 'y1', id)); call check(nf90_inquire_dimension(nc, id, len=ny))
    allocate(x1(nx), y1(ny))
    call check(nf90_inq_varid(nc, 'x1', id)); call check(nf90_get_var(nc, id, x1))
    call check(nf90_inq_varid(nc, 'y1', id)); call check(nf90_get_var(nc, id, y1))
    call read_2d(nc, 'thk', nx, ny, thk)
    call read_2d(nc, 'topg', nx, ny, topg)
    call read_2d(nc, 'artm', nx, ny, artm)
    call read_2d(nc, 'smb', nx, ny, smb)
    call read_2d(nc, 'bheatflx', nx, ny, bheatflx)
    call read_2d(nc, 'bmlt_float', nx, ny, bmlt_float)
    call check(nf90_close(nc))
  end subroutine read_input

  subroutine read_2d(nc, name, nx, ny, a)
    ! The first time slice of a (time, y1, x1) field, if the file has it.
    integer,          intent(in) :: nc, nx, ny
    character(len=*), intent(in) :: name
    real(dp), allocatable, intent(out) :: a(:,:)
    integer :: id
    if (nf90_inq_varid(nc, name, id) /= NF90_NOERR) return
    allocate(a(nx, ny))
    call check(nf90_get_var(nc, id, a, start=[1,1,1], count=[nx,ny,1]))
  end subroutine read_2d

  subroutine check(status)
    integer, intent(in) :: status
    if (status /= NF90_NOERR) then
       write(*,*) trim(nf90_strerror(status))
       stop 1
    endif
  end subroutine check

end program cism_api_test
