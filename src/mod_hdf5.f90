module hdf5_output

   use sdata, only: dp
#ifdef HDF5_OUTPUT
   use hdf5
#endif

   implicit none

   save

   private

   public :: hdf5_configure, hdf5_is_active, hdf5_is_compiled
   public :: hdf5_write_step, hdf5_write_depletion_initial, hdf5_close
   public :: hdf5_node_field_names, hdf5_node_field_id

   logical :: hdf5_is_active = .false.
   logical :: h5_file_open = .false.
   logical :: h5_has_thermal = .false.
   logical :: h5_has_transient = .false.
   logical :: h5_has_control_rods = .false.
   logical :: h5_has_boron = .false.
   logical :: h5_has_depletion = .false.
   character(len = 200) :: h5_file_name = ''
   character(len = 200) :: h5_input_name = ''

   ! Opt-in: store per-node physics fields (flux, reaction rate, power density, T-H fields)
   ! in single precision. Scalars, geometry, burnup and history always stay double.
   logical :: h5_single_precision = .false.
   integer, parameter :: sp = selected_real_kind(6, 37)

   ! Per-node fields that users may leave out with EXCLUDE in the %HDF5 card.
   ! Names are the dataset names written under /node.
   ! The last four are the depletion state; they are always written in double precision.
   integer, parameter :: n_node_fields = 12
   integer, parameter :: node_field_name_len = 32
   character(len = node_field_name_len), dimension(n_node_fields), parameter :: &
      hdf5_node_field_names = [character(len = node_field_name_len) :: &
      'flux', 'nu_fission_rate', 'power_density', 'fuel_temperature_K', &
      'moderator_temperature_K', 'coolant_density_g_cm3', &
      'fuel_centerline_temperature_K', 'clad_surface_temperature_K', &
      'burnup_MWd_kgHM', 'history_boron_ppm', 'history_moderator_temperature_K', &
      'history_fuel_temperature_K']
   logical, dimension(n_node_fields) :: h5_node_field_excluded = .false.

#ifdef HDF5_OUTPUT
   integer(HID_T) :: h5_file_id

   ! Time-major series: one extendable dataset per quantity, created on its first write, with
   ! the step as the fastest-varying axis (Fortran dimension 1, so readers see it last).
   ! Consecutive steps then sit side by side inside a chunk, and gzip can exploit how little
   ! values change between steps. Each series keeps its dataset open with a chunk cache that
   ! holds one chunk, so a chunk is compressed once, when it is full or the file is closed.
   integer, parameter :: max_series = 64
   integer :: n_series = 0
   character(len = 80), dimension(max_series) :: series_path = ''
   integer(HID_T), dimension(max_series) :: series_dset_id
   integer, dimension(max_series) :: series_rank
   integer(HSIZE_T), dimension(3, max_series) :: series_extent
   logical, dimension(max_series) :: series_single
   integer :: h5_chunk_steps = 1

   integer, parameter :: min_compress_size = 1000
   integer, parameter :: deflate_level = 4
#endif

contains

   !******************************************************************************!

   logical function hdf5_is_compiled()

#ifdef HDF5_OUTPUT
      hdf5_is_compiled = .true.
#else
      hdf5_is_compiled = .false.
#endif

   end function hdf5_is_compiled

   !******************************************************************************!

   subroutine hdf5_configure(file_name, input_name, has_thermal, has_transient, &
      has_control_rods, has_boron, has_depletion, single_precision, excluded_fields)

      character(len = *), intent(in) :: file_name
      character(len = *), intent(in) :: input_name
      logical, intent(in) :: has_thermal
      logical, intent(in) :: has_transient
      logical, intent(in) :: has_control_rods
      logical, intent(in) :: has_boron
      logical, intent(in) :: has_depletion
      logical, optional, intent(in) :: single_precision
      character(len = *), dimension(:), optional, intent(in) :: excluded_fields

      integer :: i, id

#ifdef HDF5_OUTPUT
      h5_file_name = trim(file_name)
      h5_input_name = trim(input_name)
      h5_has_thermal = has_thermal
      h5_has_transient = has_transient
      h5_has_control_rods = has_control_rods
      h5_has_boron = has_boron
      h5_has_depletion = has_depletion
      h5_single_precision = .false.
      if (present(single_precision)) h5_single_precision = single_precision
      h5_node_field_excluded = .false.
      if (present(excluded_fields)) then
         do i = 1, size(excluded_fields)
            id = hdf5_node_field_id(excluded_fields(i))
            if (id > 0) h5_node_field_excluded(id) = .true.
         end do
      end if
      hdf5_is_active = .true.
#else
      hdf5_is_active = .false.
#endif

   end subroutine hdf5_configure

   !******************************************************************************!

   integer function hdf5_node_field_id(name)

      ! Index of a per-node field in hdf5_node_field_names (case-insensitive), or 0 if unknown.

      use utils, only: upper_case

      character(len = *), intent(in) :: name

      integer :: i

      hdf5_node_field_id = 0
      do i = 1, n_node_fields
         if (upper_case(trim(adjustl(name))) == upper_case(trim(hdf5_node_field_names(i)))) then
            hdf5_node_field_id = i
            return
         end if
      end do

   end function hdf5_node_field_id

   !******************************************************************************!

   subroutine hdf5_write_step(step, time_s, reactivity, boron_concentration, power_w, node_burnup, &
      history_boron, history_moderator_temperature, history_fuel_temperature)

#ifdef HDF5_OUTPUT
      use sdata, only: ng, nnod, mode, ke, bcon, bpos, pos0, ssize, ctbeta, &
         f0, siga, sigf, nuf, vdel, pow, ppow, ftem, tfm, mtem, cden, nt
#endif

      integer, intent(in) :: step
      real(dp), intent(in) :: time_s
      real(dp), optional, intent(in) :: reactivity
      real(dp), optional, intent(in) :: boron_concentration
      real(dp), optional, intent(in) :: power_w
      real(dp), dimension(:), optional, intent(in) :: node_burnup
      real(dp), dimension(:), optional, intent(in) :: history_boron
      real(dp), dimension(:), optional, intent(in) :: history_moderator_temperature
      real(dp), dimension(:), optional, intent(in) :: history_fuel_temperature

#ifdef HDF5_OUTPUT
      real(dp) :: rho
      real(dp) :: current_power
      real(dp) :: raw_power
      real(dp) :: boron
      real(dp), dimension(1) :: scalar
      real(dp), dimension(:), allocatable :: relative_power
      real(dp), dimension(:), allocatable :: power_density
      real(dp), dimension(:), allocatable :: rod_position_cm
      real(dp), dimension(:), allocatable :: centerline
      real(dp), dimension(:), allocatable :: fuel_surface
      real(dp), dimension(:), allocatable :: clad_surface
      real(dp), dimension(:, :), allocatable :: flux
      real(dp), dimension(:, :), allocatable :: reaction_rate

      if (.not. hdf5_is_active) return

      if (.not. h5_file_open) call hdf5_open_file()

      current_power = 0._dp
      if (h5_has_thermal) then
         if (present(power_w)) then
            current_power = power_w
         else
            current_power = pow * ppow * 0.01_dp
         end if
      end if

      allocate(relative_power(nnod))
      call get_relative_power(relative_power, raw_power)

      allocate(flux(nnod, ng))
      if (h5_has_thermal .and. raw_power > 0._dp) then
         flux = f0 * current_power / raw_power
      else
         flux = f0
      end if

      if (h5_has_depletion) then
         ! Depletion step k is interval k: time and burnup at its end, solution at its start.
         call write_global_scalar(step, 'time_days', time_s / 86400._dp)
      else
         call write_global_scalar(step, 'time_s', time_s)
      end if

      if (h5_has_depletion) then
         ! BCSEARCH keeps keff at 1, so reactivity is only meaningful for FORWARD depletion.
         if (mode == 'FORWARD' .and. ke /= 0._dp) then
            rho = (ke - 1._dp) / ke
            call write_global_scalar(step, 'keff', ke)
            call write_global_scalar(step, 'reactivity', rho)
            call write_global_scalar(step, 'reactivity_pcm', rho * 1.e5_dp)
         end if
      else if (present(reactivity)) then
         rho = reactivity
         call write_global_scalar(step, 'reactivity', rho)
         call write_global_scalar(step, 'reactivity_pcm', rho * 1.e5_dp)
         if (h5_has_transient .and. ctbeta > 0._dp) then
            call write_global_scalar(step, 'reactivity_dollar', rho / ctbeta)
         end if
      else if (mode /= 'FIXEDSRC' .and. ke /= 0._dp) then
         rho = (ke - 1._dp) / ke
         call write_global_scalar(step, 'reactivity', rho)
         call write_global_scalar(step, 'reactivity_pcm', rho * 1.e5_dp)
      end if

      if (h5_has_thermal) then
         call write_global_scalar(step, 'power_W', current_power)
      end if

      if (h5_has_boron) then
         if (present(boron_concentration)) then
            boron = boron_concentration
         else
            boron = bcon
         end if
         call write_global_scalar(step, 'boron_concentration_ppm', boron)
      end if

      if (h5_has_control_rods .and. allocated(bpos)) then
         call write_global_1d(step, 'control_rod_bank_position_step', bpos)
         allocate(rod_position_cm(size(bpos)))
         rod_position_cm = pos0 + bpos * ssize
         call write_global_1d(step, 'control_rod_bank_position_cm', rod_position_cm)
         deallocate(rod_position_cm)
      end if

      if (h5_has_thermal) then
         call write_global_scalar(step, 'max_fuel_temperature_K', maxval(ftem))
         call write_global_scalar(step, 'averaged_fuel_temperature_K', active_average(ftem))
         call write_global_scalar(step, 'max_fuel_centerline_temperature_K', maxval(tfm(:, 1)))
         call write_global_scalar(step, 'max_moderator_temperature_K', maxval(mtem))
         call write_global_scalar(step, 'averaged_moderator_temperature_K', active_average(mtem))
         call write_global_scalar(step, 'max_coolant_density_g_cm3', maxval(cden))
         call write_global_scalar(step, 'averaged_coolant_density_g_cm3', active_average(cden))
      end if

      call write_node_field_2d(step, 'flux', flux)
      if (present(node_burnup)) then
         call write_node_state_1d(step, 'burnup_MWd_kgHM', node_burnup)
      end if
      if (present(history_boron)) call write_node_state_1d(step, 'history_boron_ppm', history_boron)
      if (present(history_moderator_temperature)) &
         call write_node_state_1d(step, 'history_moderator_temperature_K', history_moderator_temperature)
      if (present(history_fuel_temperature)) &
         call write_node_state_1d(step, 'history_fuel_temperature_K', history_fuel_temperature)

      allocate(power_density(nnod))
      if (h5_has_thermal) then
         power_density = relative_power * current_power * 1.e-3_dp / vdel
      else
         power_density = relative_power / vdel
      end if
      call write_node_field_1d(step, 'power_density', power_density)
      deallocate(power_density)

      allocate(reaction_rate(nnod, ng))
      reaction_rate = flux * nuf
      call write_node_field_2d(step, 'nu_fission_rate', reaction_rate)
      deallocate(reaction_rate)

      if (h5_has_thermal) then
         call write_node_field_1d(step, 'fuel_temperature_K', ftem)
         call write_node_field_1d(step, 'moderator_temperature_K', mtem)
         call write_node_field_1d(step, 'coolant_density_g_cm3', cden)

         allocate(centerline(nnod), clad_surface(nnod))
         centerline = tfm(:, 1)
         clad_surface = tfm(:, nt + 1)
         call write_node_field_1d(step, 'fuel_centerline_temperature_K', centerline)
         call write_node_field_1d(step, 'clad_surface_temperature_K', clad_surface)
         deallocate(centerline, clad_surface)
      end if

      deallocate(flux, relative_power)
#endif

   end subroutine hdf5_write_step

   !******************************************************************************!

   subroutine hdf5_write_depletion_initial(node_burnup, history_boron, &
      history_moderator_temperature, history_fuel_temperature)

      ! Write depletion step 0: the burnup and history state before the first interval.
      ! No solve has been performed yet, so no flux, power, or T-H data are stored.

      real(dp), dimension(:), intent(in) :: node_burnup, history_boron
      real(dp), dimension(:), intent(in) :: history_moderator_temperature, history_fuel_temperature

#ifdef HDF5_OUTPUT
      if (.not. hdf5_is_active) return
      if (.not. h5_file_open) call hdf5_open_file()

      call write_global_scalar(0, 'time_days', 0._dp)
      call write_node_state_1d(0, 'burnup_MWd_kgHM', node_burnup)
      call write_node_state_1d(0, 'history_boron_ppm', history_boron)
      call write_node_state_1d(0, 'history_moderator_temperature_K', history_moderator_temperature)
      call write_node_state_1d(0, 'history_fuel_temperature_K', history_fuel_temperature)
#endif

   end subroutine hdf5_write_depletion_initial

   !******************************************************************************!

   subroutine hdf5_close()

#ifdef HDF5_OUTPUT
      integer :: ierr
      integer :: i
      integer(HSIZE_T) :: n_steps

      if (h5_file_open) then
         ! Give every series the same number of steps (missing entries are NaN), then close
         ! them, which compresses and writes the chunks still held in their caches.
         n_steps = 0
         if (n_series > 0) n_steps = maxval(series_extent(1, 1:n_series))
         do i = 1, n_series
            if (series_extent(1, i) < n_steps) then
               series_extent(1, i) = n_steps
               call h5dset_extent_f(series_dset_id(i), series_extent(1:series_rank(i), i), ierr)
            end if
            call h5dclose_f(series_dset_id(i), ierr)
         end do
         n_series = 0
         series_path = ''

         call h5fclose_f(h5_file_id, ierr)
         call h5close_f(ierr)
         h5_file_open = .false.
      end if
#endif

   end subroutine hdf5_close

#ifdef HDF5_OUTPUT

   !******************************************************************************!

   subroutine hdf5_open_file()

      integer(HID_T) :: metadata_id, geometry_id, group_id
      integer :: ierr

      call h5open_f(ierr)
      call h5fcreate_f(trim(h5_file_name), H5F_ACC_TRUNC_F, h5_file_id, ierr)
      h5_file_open = .true.
      n_series = 0
      h5_chunk_steps = chunk_steps()

      call h5gcreate_f(h5_file_id, 'metadata', metadata_id, ierr)
      call write_metadata(metadata_id)
      call h5gclose_f(metadata_id, ierr)

      call h5gcreate_f(h5_file_id, 'geometry', geometry_id, ierr)
      call write_geometry(geometry_id)
      call h5gclose_f(geometry_id, ierr)

      call h5gcreate_f(h5_file_id, 'global', group_id, ierr)
      call h5gclose_f(group_id, ierr)
      call h5gcreate_f(h5_file_id, 'node', group_id, ierr)
      call h5gclose_f(group_id, ierr)

   end subroutine hdf5_open_file

   !******************************************************************************!

   integer function chunk_steps()

      ! Steps per chunk = min(HDF5_MAX_CHUNK_STEPS, expected steps,
      ! HDF5_MEMORY_BUDGET / bytes of node fields per step), at least 1.

      use, intrinsic :: iso_fortran_env, only: int64
      use sdata, only: ng, nnod, n_depl_intervals, ttot, tdiv, tstep1, tstep2
      use constants, only: HDF5_MEMORY_BUDGET, MAX_CHUNK_STEPS

      integer :: expected_steps, id, components, element_bytes
      integer(int64) :: bytes_per_step

      expected_steps = 1
      if (h5_has_depletion) then
         expected_steps = n_depl_intervals + 1
      else if (h5_has_transient .and. tstep1 > 0._dp .and. tstep2 > 0._dp) then
         expected_steps = 1 + nint(tdiv / tstep1) + nint((ttot - tdiv) / tstep2)
      end if

      bytes_per_step = 0
      do id = 1, n_node_fields
         if (.not. node_field_written(id)) cycle
         components = 1
         if (id <= 2) components = ng          ! flux and nu_fission_rate are per group
         element_bytes = 8
         if (id <= 8 .and. h5_single_precision) element_bytes = 4   ! depletion state stays double
         bytes_per_step = bytes_per_step + int(nnod, int64) * components * element_bytes
      end do

      chunk_steps = min(MAX_CHUNK_STEPS, max(expected_steps, 1))
      if (bytes_per_step > 0) &
         chunk_steps = int(min(int(chunk_steps, int64), HDF5_MEMORY_BUDGET / bytes_per_step))
      chunk_steps = max(chunk_steps, 1)

   end function chunk_steps

   !******************************************************************************!

   logical function node_field_written(id)

      ! Whether node field id is produced by this run and not excluded.

      integer, intent(in) :: id

      if (h5_node_field_excluded(id)) then
         node_field_written = .false.
      else if (id <= 3) then
         node_field_written = .true.
      else if (id <= 8) then
         node_field_written = h5_has_thermal
      else
         node_field_written = h5_has_depletion
      end if

   end function node_field_written

   !******************************************************************************!

   subroutine write_metadata(metadata_id)

      use sdata, only: mode, ng, nnod, nx, ny, nz, nxx, nyy, nzz, pow, ppow

      integer(HID_T), intent(in) :: metadata_id

      call write_int_scalar(metadata_id, 'schema_version', 2)
      call write_string(metadata_id, 'code_name', 'KOMODO')
      call write_string(metadata_id, 'input_file', trim(h5_input_name))
      call write_string(metadata_id, 'mode', trim(mode))
      call write_int_scalar(metadata_id, 'has_thermal_hydraulics', merge(1, 0, h5_has_thermal))
      call write_int_scalar(metadata_id, 'has_transient', merge(1, 0, h5_has_transient))
      call write_int_scalar(metadata_id, 'has_depletion', merge(1, 0, h5_has_depletion))

      ! Normalization and units depend only on whether T-H is on, so they are written once here.
      if (h5_has_thermal) then
         call write_string(metadata_id, 'normalization', 'absolute')
         call write_string(metadata_id, 'flux_units', 'n/cm2/s')
         call write_string(metadata_id, 'reaction_rate_units', '1/s')
         call write_string(metadata_id, 'power_density_units', 'kW/cm3')
      else
         call write_string(metadata_id, 'normalization', 'relative')
         call write_string(metadata_id, 'flux_units', 'relative')
         call write_string(metadata_id, 'reaction_rate_units', 'relative')
         call write_string(metadata_id, 'power_density_units', 'relative_per_cm3')
      end if

      call write_string(metadata_id, 'node_field_precision', &
         merge('single', 'double', h5_single_precision))
      if (any(h5_node_field_excluded)) then
         call write_string_1d(metadata_id, 'excluded_node_fields', &
            pack(hdf5_node_field_names, h5_node_field_excluded))
      end if
      call write_int_scalar(metadata_id, 'steps_per_chunk', h5_chunk_steps)
      call write_int_scalar(metadata_id, 'number_of_groups', ng)
      call write_int_scalar(metadata_id, 'number_of_nodes', nnod)
      call write_int_scalar(metadata_id, 'nx', nx)
      call write_int_scalar(metadata_id, 'ny', ny)
      call write_int_scalar(metadata_id, 'nz', nz)
      call write_int_scalar(metadata_id, 'nxx', nxx)
      call write_int_scalar(metadata_id, 'nyy', nyy)
      call write_int_scalar(metadata_id, 'nzz', nzz)

      if (h5_has_thermal) then
         call write_real_scalar(metadata_id, 'full_power_W', pow)
         ! With depletion the power level changes per interval and is stored in global/power_W.
         if (.not. h5_has_depletion) then
            call write_real_scalar(metadata_id, 'percent_power', ppow)
            call write_real_scalar(metadata_id, 'operating_power_W', pow * ppow * 0.01_dp)
         end if
      end if

   end subroutine write_metadata

   !******************************************************************************!

   subroutine write_geometry(geometry_id)

      use sdata, only: ix, iy, iz, mat, vdel, xdel, ydel, zdel, rpos, rdel, fbmap

      integer(HID_T), intent(in) :: geometry_id

      call write_int_1d(geometry_id, 'ix', ix)
      call write_int_1d(geometry_id, 'iy', iy)
      call write_int_1d(geometry_id, 'iz', iz)
      call write_int_1d(geometry_id, 'material', mat)
      call write_real_1d(geometry_id, 'node_volume_cm3', vdel)
      call write_real_1d(geometry_id, 'x_width_cm', xdel)
      call write_real_1d(geometry_id, 'y_width_cm', ydel)
      call write_real_1d(geometry_id, 'z_width_cm', zdel)

      if (h5_has_thermal) then
         if (allocated(rpos)) call write_real_1d(geometry_id, 'fuel_radial_mesh_position_m', rpos)
         if (allocated(rdel)) call write_real_1d(geometry_id, 'fuel_radial_mesh_delta_m', rdel)
      end if

      if (h5_has_control_rods) then
         if (allocated(fbmap)) call write_int_2d(geometry_id, 'control_rod_bank_map', fbmap)
      end if

   end subroutine write_geometry

   !******************************************************************************!

   subroutine get_relative_power(relative_power, raw_power)

      use sdata, only: ng, nnod, f0, sigf, vdel

      real(dp), dimension(:), intent(out) :: relative_power
      real(dp), intent(out) :: raw_power

      integer :: g, n
      real(dp) :: p

      relative_power = 0._dp
      do g = 1, ng
         do n = 1, nnod
            p = f0(n, g) * sigf(n, g) * vdel(n)
            if (p < 0._dp) p = 0._dp
            relative_power(n) = relative_power(n) + p
         end do
      end do

      raw_power = 0._dp
      do n = 1, nnod
         raw_power = raw_power + relative_power(n)
      end do

      if (raw_power > 0._dp) then
         do n = 1, nnod
            relative_power(n) = relative_power(n) / raw_power
         end do
      end if

   end subroutine get_relative_power

   !******************************************************************************!

   real(dp) function active_average(values)

      use sdata, only: nnod, ng, nuf, vdel

      real(dp), dimension(:), intent(in) :: values

      integer :: n
      real(dp) :: weighted_sum
      real(dp) :: volume_sum

      weighted_sum = 0._dp
      volume_sum = 0._dp
      do n = 1, nnod
         if (nuf(n, ng) > 0._dp) then
            weighted_sum = weighted_sum + values(n) * vdel(n)
            volume_sum = volume_sum + vdel(n)
         end if
      end do

      if (volume_sum > 0._dp) then
         active_average = weighted_sum / volume_sum
      else
         active_average = 0._dp
      end if

   end function active_average

   !******************************************************************************!

   subroutine write_real_scalar(loc_id, name, value)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      real(dp), intent(in) :: value

      real(dp), dimension(1) :: data

      data(1) = value
      call write_real_1d(loc_id, name, data)

   end subroutine write_real_scalar

   !******************************************************************************!

   subroutine write_int_scalar(loc_id, name, value)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      integer, intent(in) :: value

      integer, dimension(1) :: data

      data(1) = value
      call write_int_1d(loc_id, name, data)

   end subroutine write_int_scalar

   !******************************************************************************!

   subroutine write_real_1d(loc_id, name, data)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      real(dp), dimension(:), intent(in) :: data

      integer(HID_T) :: space_id, dataset_id
      integer(HSIZE_T), dimension(1) :: dims
      integer :: ierr

      dims(1) = size(data, 1)
      call h5screate_simple_f(1, dims, space_id, ierr)
      call create_float_dataset(loc_id, name, H5T_NATIVE_DOUBLE, space_id, dims, .false., dataset_id)
      call h5dwrite_f(dataset_id, H5T_NATIVE_DOUBLE, data, dims, ierr)
      call h5dclose_f(dataset_id, ierr)
      call h5sclose_f(space_id, ierr)

   end subroutine write_real_1d

   !******************************************************************************!

   subroutine write_global_scalar(step, name, value)

      ! Write one step of a scalar series under /global; readers see shape (step).

      integer, intent(in) :: step
      character(len = *), intent(in) :: name
      real(dp), intent(in) :: value

      integer(HSIZE_T), dimension(0) :: no_components

      call write_series('global/' // trim(name), step, [value], no_components, .false.)

   end subroutine write_global_scalar

   !******************************************************************************!

   subroutine write_global_1d(step, name, data)

      ! Write one step of a vector series under /global; readers see shape (component, step).

      integer, intent(in) :: step
      character(len = *), intent(in) :: name
      real(dp), dimension(:), intent(in) :: data

      call write_series('global/' // trim(name), step, data, [int(size(data), HSIZE_T)], .false.)

   end subroutine write_global_1d

   !******************************************************************************!

   subroutine write_node_field_1d(step, name, data)

      ! Write one step of a per-node physics field, in single precision when that option is on.
      ! Readers see shape (node, step).

      integer, intent(in) :: step
      character(len = *), intent(in) :: name
      real(dp), dimension(:), intent(in) :: data

      if (is_excluded_node_field(name)) return
      call write_series('node/' // trim(name), step, data, [int(size(data), HSIZE_T)], &
         h5_single_precision)

   end subroutine write_node_field_1d

   !******************************************************************************!

   subroutine write_node_field_2d(step, name, data)

      ! Write one step of a per-node, per-group physics field (data is node x group),
      ! in single precision when that option is on. Readers see shape (node, group, step).

      integer, intent(in) :: step
      character(len = *), intent(in) :: name
      real(dp), dimension(:, :), intent(in) :: data

      if (is_excluded_node_field(name)) return
      call write_series('node/' // trim(name), step, reshape(transpose(data), [size(data)]), &
         [int(size(data, 2), HSIZE_T), int(size(data, 1), HSIZE_T)], h5_single_precision)

   end subroutine write_node_field_2d

   !******************************************************************************!

   subroutine write_node_state_1d(step, name, data)

      ! Write one step of a per-node depletion state field (burnup, history) unless it is
      ! excluded. Always double precision, so the state keeps full accuracy.

      integer, intent(in) :: step
      character(len = *), intent(in) :: name
      real(dp), dimension(:), intent(in) :: data

      if (is_excluded_node_field(name)) return
      call write_series('node/' // trim(name), step, data, [int(size(data), HSIZE_T)], .false.)

   end subroutine write_node_state_1d

   !******************************************************************************!

   subroutine write_series(path, step, values, components, use_single)

      ! Write step `step` (counted from 0) of the time-major series at `path`, creating it on
      ! first use. `values` holds one step in the Fortran order of `components`.

      use, intrinsic :: iso_c_binding, only: c_loc

      character(len = *), intent(in) :: path
      integer, intent(in) :: step
      real(dp), dimension(:), intent(in) :: values
      integer(HSIZE_T), dimension(:), intent(in) :: components
      logical, intent(in) :: use_single

      integer :: id, rank, ierr
      integer(HSIZE_T), dimension(3) :: offset, count
      integer(HID_T) :: file_space, memory_space
      real(dp), dimension(:), allocatable, target :: buffer_dp
      real(sp), dimension(:), allocatable, target :: buffer_sp

      id = find_series(path)
      if (id == 0) id = create_series(path, step, components, use_single)
      rank = series_rank(id)

      if (int(step, HSIZE_T) + 1 > series_extent(1, id)) then
         series_extent(1, id) = int(step, HSIZE_T) + 1
         call h5dset_extent_f(series_dset_id(id), series_extent(1:rank, id), ierr)
      end if

      offset = 0
      offset(1) = int(step, HSIZE_T)
      count(1) = 1
      count(2:rank) = components
      call h5dget_space_f(series_dset_id(id), file_space, ierr)
      call h5sselect_hyperslab_f(file_space, H5S_SELECT_SET_F, offset(1:rank), count(1:rank), ierr)
      call h5screate_simple_f(rank, count(1:rank), memory_space, ierr)

      if (series_single(id)) then
         allocate(buffer_sp(size(values)))
         buffer_sp = to_single(values)
         call h5dwrite_f(series_dset_id(id), h5kind_to_type(sp, H5_REAL_KIND), c_loc(buffer_sp(1)), &
            ierr, mem_space_id = memory_space, file_space_id = file_space)
      else
         allocate(buffer_dp(size(values)))
         buffer_dp = values
         call h5dwrite_f(series_dset_id(id), h5kind_to_type(dp, H5_REAL_KIND), c_loc(buffer_dp(1)), &
            ierr, mem_space_id = memory_space, file_space_id = file_space)
      end if

      call h5sclose_f(memory_space, ierr)
      call h5sclose_f(file_space, ierr)

   end subroutine write_series

   !******************************************************************************!

   integer function find_series(path)

      character(len = *), intent(in) :: path

      integer :: i

      find_series = 0
      do i = 1, n_series
         if (trim(series_path(i)) == trim(path)) then
            find_series = i
            return
         end if
      end do

   end function find_series

   !******************************************************************************!

   integer function create_series(path, step, components, use_single) result(id)

      ! Create an extendable series dataset. Steps before `step` and steps never written
      ! hold the fill value NaN.

      use, intrinsic :: iso_c_binding, only: c_loc
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan

      character(len = *), intent(in) :: path
      integer, intent(in) :: step
      integer(HSIZE_T), dimension(:), intent(in) :: components
      logical, intent(in) :: use_single

      integer :: rank, ierr
      integer(HSIZE_T), dimension(3) :: max_extent, chunk
      integer(HID_T) :: space_id, dcpl_id, dapl_id, file_type
      integer(SIZE_T) :: cache_bytes
      real(dp), target :: fill_dp
      real(sp), target :: fill_sp

      if (n_series >= max_series) then
         write(*, *) '  ERROR: TOO MANY HDF5 SERIES, INCREASE max_series IN mod_hdf5.f90'
         stop
      end if
      n_series = n_series + 1
      id = n_series
      rank = 1 + size(components)

      series_path(id) = path
      series_rank(id) = rank
      series_single(id) = use_single
      series_extent(:, id) = 0
      series_extent(1, id) = int(step, HSIZE_T) + 1
      series_extent(2:rank, id) = components
      max_extent(1) = H5S_UNLIMITED_F
      max_extent(2:rank) = components
      chunk(1) = int(h5_chunk_steps, HSIZE_T)
      chunk(2:rank) = components

      call h5screate_simple_f(rank, series_extent(1:rank, id), space_id, ierr, max_extent(1:rank))

      call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
      call h5pset_chunk_f(dcpl_id, rank, chunk(1:rank), ierr)
      if (use_single) then
         file_type = H5T_IEEE_F32LE
         fill_sp = ieee_value(fill_sp, ieee_quiet_nan)
         call h5pset_fill_value_f(dcpl_id, h5kind_to_type(sp, H5_REAL_KIND), c_loc(fill_sp), ierr)
      else
         file_type = H5T_NATIVE_DOUBLE
         fill_dp = ieee_value(fill_dp, ieee_quiet_nan)
         call h5pset_fill_value_f(dcpl_id, h5kind_to_type(dp, H5_REAL_KIND), c_loc(fill_dp), ierr)
      end if
      ! Shuffle groups the same byte of consecutive steps together, which is what lets gzip
      ! exploit the small change between steps. With one step per chunk it only helps single
      ! precision; for double it enlarges the data.
      if (product(chunk(1:rank)) >= min_compress_size .and. deflate_is_available()) then
         if (use_single .or. h5_chunk_steps > 1) call h5pset_shuffle_f(dcpl_id, ierr)
         call h5pset_deflate_f(dcpl_id, deflate_level, ierr)
      end if

      ! The cache must hold a whole chunk, otherwise every step would recompress it.
      cache_bytes = int(product(chunk(1:rank)) * merge(4, 8, use_single), SIZE_T)
      cache_bytes = max(cache_bytes + 1024_SIZE_T, 65536_SIZE_T)
      call h5pcreate_f(H5P_DATASET_ACCESS_F, dapl_id, ierr)
      call h5pset_chunk_cache_f(dapl_id, 521_SIZE_T, cache_bytes, 1.0, ierr)

      call h5dcreate_f(h5_file_id, trim(path), file_type, space_id, series_dset_id(id), ierr, &
         dcpl_id = dcpl_id, dapl_id = dapl_id)

      call h5pclose_f(dapl_id, ierr)
      call h5pclose_f(dcpl_id, ierr)
      call h5sclose_f(space_id, ierr)

   end function create_series

   !******************************************************************************!

   logical function deflate_is_available()

      integer :: ierr

      call h5zfilter_avail_f(H5Z_FILTER_DEFLATE_F, deflate_is_available, ierr)
      if (ierr /= 0) deflate_is_available = .false.

   end function deflate_is_available

   !******************************************************************************!

   logical function is_excluded_node_field(name)

      character(len = *), intent(in) :: name

      integer :: id

      id = hdf5_node_field_id(name)
      is_excluded_node_field = .false.
      if (id > 0) is_excluded_node_field = h5_node_field_excluded(id)

   end function is_excluded_node_field

   !******************************************************************************!

   elemental real(sp) function to_single(value)

      ! Convert to single precision without raising floating-point exceptions:
      ! magnitudes below the smallest normal single are flushed to zero,
      ! and magnitudes above the largest single are clamped to it.

      real(dp), intent(in) :: value

      if (abs(value) < real(tiny(1._sp), dp)) then
         to_single = 0._sp
      else if (value > real(huge(1._sp), dp)) then
         to_single = huge(1._sp)
      else if (value < -real(huge(1._sp), dp)) then
         to_single = -huge(1._sp)
      else
         to_single = real(value, sp)
      end if

   end function to_single

   !******************************************************************************!

   subroutine create_float_dataset(loc_id, name, type_id, space_id, dims, use_shuffle, dataset_id)

      ! Create a floating-point dataset, gzip-compressed when it is large enough to benefit.
      ! Each dataset is written whole, so one chunk spans the full array.
      ! For these single-step datasets shuffle helps single precision but enlarges double, so it is opt-in.
      ! Falls back to an uncompressed dataset if the HDF5 library lacks the deflate filter.

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      integer(HID_T), intent(in) :: type_id
      integer(HID_T), intent(in) :: space_id
      integer(HSIZE_T), dimension(:), intent(in) :: dims
      logical, intent(in) :: use_shuffle
      integer(HID_T), intent(out) :: dataset_id

      integer(HID_T) :: dcpl_id
      integer :: ierr

      if (product(dims) >= min_compress_size .and. deflate_is_available()) then
         call h5pcreate_f(H5P_DATASET_CREATE_F, dcpl_id, ierr)
         call h5pset_chunk_f(dcpl_id, size(dims), dims, ierr)
         if (use_shuffle) call h5pset_shuffle_f(dcpl_id, ierr)
         call h5pset_deflate_f(dcpl_id, deflate_level, ierr)
         call h5dcreate_f(loc_id, trim(name), type_id, space_id, dataset_id, ierr, &
            dcpl_id = dcpl_id)
         call h5pclose_f(dcpl_id, ierr)
      else
         call h5dcreate_f(loc_id, trim(name), type_id, space_id, dataset_id, ierr)
      end if

   end subroutine create_float_dataset

   !******************************************************************************!

   subroutine write_int_1d(loc_id, name, data)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      integer, dimension(:), intent(in) :: data

      integer(HID_T) :: space_id, dataset_id
      integer(HSIZE_T), dimension(1) :: dims
      integer :: ierr

      dims(1) = size(data, 1)
      call h5screate_simple_f(1, dims, space_id, ierr)
      call h5dcreate_f(loc_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, ierr)
      call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, data, dims, ierr)
      call h5dclose_f(dataset_id, ierr)
      call h5sclose_f(space_id, ierr)

   end subroutine write_int_1d

   !******************************************************************************!

   subroutine write_int_2d(loc_id, name, data)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      integer, dimension(:, :), intent(in) :: data

      integer(HID_T) :: space_id, dataset_id
      integer(HSIZE_T), dimension(2) :: dims
      integer :: ierr
      integer, dimension(:, :), allocatable :: buffer

      allocate(buffer(size(data, 2), size(data, 1)))
      buffer = transpose(data)
      dims(1) = size(buffer, 1)
      dims(2) = size(buffer, 2)
      call h5screate_simple_f(2, dims, space_id, ierr)
      call h5dcreate_f(loc_id, trim(name), H5T_NATIVE_INTEGER, space_id, dataset_id, ierr)
      call h5dwrite_f(dataset_id, H5T_NATIVE_INTEGER, buffer, dims, ierr)
      call h5dclose_f(dataset_id, ierr)
      call h5sclose_f(space_id, ierr)
      deallocate(buffer)

   end subroutine write_int_2d

   !******************************************************************************!

   subroutine write_string(loc_id, name, value)

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      character(len = *), intent(in) :: value

      integer(HID_T) :: type_id, space_id, dataset_id
      integer(HSIZE_T), dimension(1) :: dims
      integer(SIZE_T) :: string_size
      integer :: ierr
      character(len = 200) :: buffer

      buffer = ''
      buffer = trim(value)
      dims(1) = 1
      string_size = len(buffer)

      call h5tcopy_f(H5T_FORTRAN_S1, type_id, ierr)
      call h5tset_size_f(type_id, string_size, ierr)
      call h5screate_simple_f(1, dims, space_id, ierr)
      call h5dcreate_f(loc_id, trim(name), type_id, space_id, dataset_id, ierr)
      call h5dwrite_f(dataset_id, type_id, buffer, dims, ierr)
      call h5dclose_f(dataset_id, ierr)
      call h5sclose_f(space_id, ierr)
      call h5tclose_f(type_id, ierr)

   end subroutine write_string

   !******************************************************************************!

   subroutine write_string_1d(loc_id, name, values)

      use, intrinsic :: iso_c_binding, only: c_loc

      integer(HID_T), intent(in) :: loc_id
      character(len = *), intent(in) :: name
      character(len = *), dimension(:), intent(in) :: values

      integer(HID_T) :: type_id, space_id, dataset_id
      integer(HSIZE_T), dimension(1) :: dims
      integer(SIZE_T) :: string_size
      integer :: ierr
      character(len = node_field_name_len), dimension(:), allocatable, target :: buffer

      allocate(buffer(size(values)))
      buffer = values
      dims(1) = size(buffer)
      string_size = node_field_name_len

      call h5tcopy_f(H5T_FORTRAN_S1, type_id, ierr)
      call h5tset_size_f(type_id, string_size, ierr)
      call h5screate_simple_f(1, dims, space_id, ierr)
      call h5dcreate_f(loc_id, trim(name), type_id, space_id, dataset_id, ierr)
      call h5dwrite_f(dataset_id, type_id, c_loc(buffer(1)(1:1)), ierr)
      call h5dclose_f(dataset_id, ierr)
      call h5sclose_f(space_id, ierr)
      call h5tclose_f(type_id, ierr)
      deallocate(buffer)

   end subroutine write_string_1d

#endif

end module hdf5_output
