module dlib

   ! Purpose:
   !    Macroscopic depletion library (%DLIB card). Reads a KOMODO_DEPL library of
   !    burnup-dependent XS curves, tracks node burnup and history conditions, and
   !    builds node XS as: BASE curve + current/history branch deltas (or reflector
   !    interaction deltas) + control rod deltas, all interpolated in burnup.

   use sdata, only: dp
   implicit none
   private

   public :: dlib_initialize, dlib_xs_updt, dlib_update_node_history
   public :: dlib_get_node_burnup, dlib_get_node_history, dlib_set_node_state
   public :: dlib_get_hm_density, dlib_get_material_name, dlib_is_fuel

   real(dp), parameter :: key_tolerance = 1.e-8_dp
   real(dp), parameter :: burnup_tolerance = 1.e-8_dp
   ! Burnup (MWd/kgHM) beyond a curve's last point that is linearly extrapolated from its last segment.
   real(dp), parameter :: burnup_extrapolation_limit = 10._dp
   integer, parameter :: maximum_interaction_corners = 64
   character(len = 40), dimension(6), parameter :: family_names = (/ character(len = 40) :: &
      'CURRENT_BORON', 'CURRENT_MODERATOR_TEMPERATURE', 'CURRENT_FUEL_TEMPERATURE', &
      'HISTORY_BORON', 'HISTORY_MODERATOR_TEMPERATURE', 'HISTORY_FUEL_TEMPERATURE' /)

   type :: dlib_curve
      character(len = 40) :: kind = ''
      character(len = 64) :: label = ''
      real(dp), dimension(6) :: key = 0._dp
      integer :: nkey = 0
      real(dp), dimension(:), allocatable :: burnup
      real(dp), dimension(:, :), allocatable :: values
      ! Only the fields used by the XS update (see xs_field), stored contiguously per point.
      real(dp), dimension(:, :), allocatable :: xs
   end type dlib_curve

   type :: dlib_material
      integer :: composition_id = 0
      character(len = 64) :: name = ''
      character(len = 16) :: kind = ''
      logical :: is_fuel = .false.
      real(dp) :: reference_fuel_temperature = 0._dp
      real(dp) :: reference_moderator_temperature = 0._dp
      real(dp) :: reference_boron = 0._dp
      real(dp) :: hm_smeared_density = 0._dp
      integer :: base_curve = 0
      logical :: has_reflector_interactions = .false.
      integer, dimension(6) :: family_point_count = 0
      integer, dimension(:, :), allocatable :: family_point_curve
      real(dp), dimension(:, :), allocatable :: family_point_key
      integer :: interaction_count = 0
      integer, dimension(6) :: interaction_axis_count = 0
      logical, dimension(6, 6) :: interaction_tied = .false.
      integer, dimension(:), allocatable :: interaction_curve
      integer, dimension(:, :), allocatable :: interaction_axis_index
      integer, dimension(:), allocatable :: interaction_order
      real(dp), dimension(:, :), allocatable :: interaction_axes
      real(dp), dimension(:), allocatable :: fission_spectrum
      character(len = 64), dimension(:), allocatable :: field_names
      integer :: curve_count = 0
      integer :: curve_capacity = 0
      type(dlib_curve), dimension(:), allocatable :: curves
   end type dlib_material

   type(dlib_material), dimension(:), allocatable, save :: library_materials
   integer, dimension(:), allocatable, save :: mat_to_library
   real(dp), dimension(:), allocatable, save :: node_burnup
   real(dp), dimension(:), allocatable, save :: node_history_boron
   real(dp), dimension(:), allocatable, save :: node_history_moderator_temperature
   real(dp), dimension(:), allocatable, save :: node_history_fuel_temperature
   integer, dimension(:), allocatable, save :: index_transport, index_siga
   integer, dimension(:), allocatable, save :: index_nusigf, index_kappa_fission
   integer, dimension(:), allocatable, save :: index_adf
   integer, dimension(:, :), allocatable, save :: index_scattering
   ! The index_* arrays point into the compact curve%xs slab; xs_field maps each slab slot to
   ! its library FIELDS position.
   integer, dimension(:), allocatable, save :: xs_field
   integer, save :: nxs = 0
   integer, save :: library_ng = 0, maximum_curve_count = 0
   integer, save :: ounit = 6
   logical, save :: library_loaded = .false.

contains

   subroutine dlib_initialize(output_unit)

      ! Purpose: To load the library, map KOMODO materials to library materials,
      !          set the fission spectrum, and initialize node burnup and history

      use sdata, only: ng, nmat, nnod, mat, chi, ccnuf, ccsigf, dlib_library, &
         dlib_composition_id, dlib_initial_burnup

      integer, intent(in) :: output_unit
      integer :: i, n, material_index
      real(dp), dimension(:), allocatable :: base_values

      if (library_loaded) return
      ounit = output_unit

      call read_library(trim(dlib_library))
      if (library_ng /= ng) call dlib_error('GROUPS changed between input parsing and library loading')
      if (.not. allocated(dlib_composition_id)) call dlib_error('DLIB material mapping is missing')
      if (.not. allocated(dlib_initial_burnup)) call dlib_error('DLIB initial burnup data are missing')
      if (size(dlib_composition_id) /= nmat .or. size(dlib_initial_burnup) /= nmat) then
         call dlib_error('material mapping size does not match NMAT')
      end if

      allocate(mat_to_library(nmat))
      do i = 1, nmat
         material_index = find_material(dlib_composition_id(i))
         if (material_index == 0) then
            call dlib_error('composition ID is not present in the depletion library')
         end if
         mat_to_library(i) = material_index
      end do

      if (allocated(chi)) then
         if (size(chi, 1) /= nmat .or. size(chi, 2) /= ng) then
            call dlib_error('fission spectrum array dimensions do not match DLIB')
         end if
      else
         allocate(chi(nmat, ng))
      end if
      ! ccnuf/ccsigf stay .true. only if no material has fission data.
      ccnuf = .true.
      ccsigf = .true.
      allocate(base_values(nxs))
      do i = 1, nmat
         associate (material => library_materials(mat_to_library(i)))
            chi(i, :) = material%fission_spectrum
            call curve_values_at_burnup(mat_to_library(i), material%base_curve, &
               dlib_initial_burnup(i), base_values)
            if (any(material%fission_spectrum /= 0._dp) .and. base_values(index_nusigf(1)) > 0._dp) &
               ccnuf = .false.
            if (base_values(index_kappa_fission(1)) > 0._dp) ccsigf = .false.
         end associate
      end do
      if (ccnuf) call dlib_error('library contains no positive nu-fission cross section')
      if (ccsigf) call dlib_error('library contains no positive fission energy cross section')

      allocate(node_burnup(nnod), node_history_boron(nnod), &
         node_history_moderator_temperature(nnod), node_history_fuel_temperature(nnod))
      do n = 1, nnod
         if (mat(n) < 1 .or. mat(n) > nmat) call dlib_error('node material ID is outside the DLIB mapping')
         node_burnup(n) = dlib_initial_burnup(mat(n))
         ! Treat the specified initial inventory as having followed reference conditions.
         associate (material => library_materials(mat_to_library(mat(n))))
            node_history_boron(n) = material%reference_boron
            node_history_moderator_temperature(n) = material%reference_moderator_temperature
            node_history_fuel_temperature(n) = material%reference_fuel_temperature
         end associate
      end do

      library_loaded = .true.
      write(ounit, *) ' FULL DLIB CURVES   : ', trim(dlib_library)
      write(ounit, *) ' LIBRARY MATERIALS  : ', size(library_materials)
      write(ounit, *) ' ...Depletion library curves are loaded...'

   end subroutine dlib_initialize

   !******************************************************************************!

   subroutine read_library(path)

      ! Purpose: To read and validate the whole depletion library file into library_materials

      character(len = *), intent(in) :: path
      integer, parameter :: library_unit = 998
      integer :: ios, version, count_materials
      integer :: expected_materials
      logical :: found_signature, found_groups, found_end
      character(len = 4096) :: line
      character(len = 64) :: keyword
      type(dlib_material) :: material

      open(unit = library_unit, file = path, status = 'OLD', action = 'READ', iostat = ios)
      if (ios /= 0) call dlib_error('cannot open depletion library: ' // trim(path))

      found_signature = .false.
      found_groups = .false.
      found_end = .false.
      library_ng = 0
      maximum_curve_count = 0
      expected_materials = count_library_materials(path)
      if (expected_materials < 1) call dlib_error('library has no MATERIAL entries')
      allocate(library_materials(expected_materials))
      count_materials = 0

      do
         call next_library_line(library_unit, line, ios)
         if (ios < 0) exit
         if (ios /= 0) call dlib_error('error reading depletion library')

         if (.not. found_signature) then
            read(line, *, iostat = ios) keyword, version
            if (ios /= 0) call dlib_error('invalid depletion library signature')
            if (trim(keyword) /= 'KOMODO_DEPL' .or. version /= 1) then
               call dlib_error('unsupported library format; expected KOMODO_DEPL 1')
            end if
            found_signature = .true.
            cycle
         end if

         read(line, *, iostat = ios) keyword
         if (ios /= 0) cycle
         select case (trim(keyword))
          case ('GROUPS')
            if (found_groups) call dlib_error('duplicate GROUPS entry in library')
            read(line, *, iostat = ios) keyword, library_ng
            if (ios /= 0 .or. library_ng < 1) call dlib_error('invalid GROUPS entry in library')
            found_groups = .true.
          case ('MATERIAL')
            if (.not. found_groups) call dlib_error('GROUPS must precede MATERIAL entries')
            call read_material(library_unit, line, material)
            call append_material(material, count_materials)
            maximum_curve_count = max(maximum_curve_count, material%curve_count)
          case ('END_LIBRARY')
            found_end = .true.
            exit
          case default
            continue
         end select
      end do

      close(library_unit)
      if (.not. found_signature) call dlib_error('depletion library is empty')
      if (.not. found_groups) call dlib_error('GROUPS entry is missing from library')
      if (.not. found_end) call dlib_error('END_LIBRARY entry is missing from library')
      if (count_materials < 1) call dlib_error('library has no MATERIAL entries')
      if (count_materials /= expected_materials) then
         call dlib_error('MATERIAL count changed while reading the depletion library')
      end if
      call validate_library_fields()

   end subroutine read_library

   !******************************************************************************!

   integer function count_library_materials(path)

      ! Purpose: To count MATERIAL entries so library_materials can be allocated once

      character(len = *), intent(in) :: path
      integer, parameter :: count_unit = 995
      integer :: ios
      character(len = 4096) :: line
      character(len = 64) :: keyword

      count_library_materials = 0
      open(unit = count_unit, file = path, status = 'old', action = 'read', iostat = ios)
      if (ios /= 0) call dlib_error('cannot open depletion library: ' // trim(path))
      do
         call next_library_line(count_unit, line, ios)
         if (ios < 0) exit
         if (ios /= 0) call dlib_error('error reading depletion library')
         keyword = ''
         read(line, *, iostat = ios) keyword
         if (ios == 0 .and. trim(keyword) == 'MATERIAL') then
            count_library_materials = count_library_materials + 1
         end if
      end do
      close(count_unit)
   end function count_library_materials

   !******************************************************************************!

   subroutine read_material(unit, header, material)

      ! Purpose: To read one MATERIAL ... END_MATERIAL block, validate it and build its lookups

      integer, intent(in) :: unit
      character(len = *), intent(in) :: header
      type(dlib_material), intent(out) :: material

      integer :: ios, nfield, i, j
      logical :: found_fields, found_spectrum, found_hm, found_ref_fuel, found_ref_mod, found_ref_boron
      character(len = 4096) :: line
      character(len = 64) :: keyword, token

      read(header, *, iostat = ios) keyword, material%composition_id, material%name, material%kind
      if (ios /= 0) call dlib_error('invalid MATERIAL entry in library')
      if (material%composition_id < 1) call dlib_error('library composition IDs must be positive')
      if (material%kind /= 'FUEL' .and. material%kind /= 'REFLECTOR') then
         call dlib_error('MATERIAL kind must be FUEL or REFLECTOR')
      end if
      material%is_fuel = material%kind == 'FUEL'

      found_fields = .false.
      found_spectrum = .false.
      found_hm = .false.
      found_ref_fuel = .false.
      found_ref_mod = .false.
      found_ref_boron = .false.
      nfield = 0

      do
         call next_library_line(unit, line, ios)
         if (ios < 0) call dlib_error('unexpected end of file inside MATERIAL')
         if (ios /= 0) call dlib_error('error reading MATERIAL data')
         read(line, *, iostat = ios) keyword
         if (ios /= 0) cycle

         select case (trim(keyword))
          case ('END_MATERIAL')
            exit
          case ('FIELDS')
            if (found_fields) call dlib_error('duplicate FIELDS entry in MATERIAL')
            read(line, *, iostat = ios) keyword, nfield
            if (ios /= 0 .or. nfield < 1) call dlib_error('invalid FIELDS entry')
            allocate(material%field_names(nfield))
            read(line, *, iostat = ios) keyword, nfield, (material%field_names(i), i = 1, nfield)
            if (ios /= 0) call dlib_error('field count does not match FIELDS entry')
            found_fields = .true.
          case ('FISSION_SPECTRUM')
            if (found_spectrum) call dlib_error('duplicate FISSION_SPECTRUM entry in MATERIAL')
            allocate(material%fission_spectrum(library_ng))
            read(line, *, iostat = ios) keyword, (material%fission_spectrum(i), i = 1, library_ng)
            if (ios /= 0) call dlib_error('invalid FISSION_SPECTRUM entry')
            found_spectrum = .true.
          case ('HM_SMEARED_DENSITY_KG_M3')
            if (found_hm) call dlib_error('duplicate HM_SMEARED_DENSITY_KG_M3 entry in MATERIAL')
            token = trim(adjustl(line(len_trim(keyword) + 1:)))
            if (trim(token) == 'N/A') then
               material%hm_smeared_density = 0._dp
            else
               read(token, *, iostat = ios) material%hm_smeared_density
               if (ios /= 0) call dlib_error('invalid HM_SMEARED_DENSITY_KG_M3 value')
            end if
            found_hm = .true.
          case ('REFERENCE_FUEL_TEMPERATURE_K')
            read(line, *, iostat = ios) keyword, material%reference_fuel_temperature
            if (ios /= 0) call dlib_error('invalid reference fuel temperature')
            found_ref_fuel = .true.
          case ('REFERENCE_MODERATOR_TEMPERATURE_K')
            read(line, *, iostat = ios) keyword, material%reference_moderator_temperature
            if (ios /= 0) call dlib_error('invalid reference moderator temperature')
            found_ref_mod = .true.
          case ('REFERENCE_BORON_PPM')
            read(line, *, iostat = ios) keyword, material%reference_boron
            if (ios /= 0) call dlib_error('invalid reference boron concentration')
            found_ref_boron = .true.
          case ('CURVE')
            if (.not. found_fields) call dlib_error('FIELDS must precede CURVE entries')
            call read_curve(unit, line, material)
          case ('SOURCE_CAX', 'BURNUP_UNIT', 'MACRO_XS_UNIT', 'KAPPA_FISSION_UNIT', &
             'ADF_UNIT', 'BETA_UNIT', 'LAMBDA_UNIT', 'INV_VELOCITY_UNIT', &
             'TEMPERATURE_UNIT', 'BORON_UNIT', 'HM_SMEARED_DENSITY_UNIT')
            continue
          case default
            call dlib_error('unrecognized MATERIAL entry: ' // trim(keyword))
         end select
      end do

      if (.not. found_fields) call dlib_error('FIELDS entry is missing from MATERIAL')
      if (.not. found_spectrum) call dlib_error('FISSION_SPECTRUM entry is missing from MATERIAL')
      if (.not. found_hm) call dlib_error('HM_SMEARED_DENSITY_KG_M3 entry is missing from MATERIAL')
      if (.not. found_ref_fuel .or. .not. found_ref_mod .or. .not. found_ref_boron) then
         call dlib_error('reference operating conditions are incomplete in MATERIAL')
      end if
      if (material%is_fuel .and. material%hm_smeared_density <= 0._dp) then
         call dlib_error('FUEL MATERIAL requires positive HM smeared density')
      end if
      if (.not. ieee_finite(material%hm_smeared_density)) then
         call dlib_error('HM smeared density must be finite')
      end if
      if (.not. ieee_finite(material%reference_fuel_temperature) .or. &
         .not. ieee_finite(material%reference_moderator_temperature) .or. &
         .not. ieee_finite(material%reference_boron)) then
         call dlib_error('reference operating conditions must be finite')
      end if
      if (material%curve_count < 1) call dlib_error('MATERIAL has no curves')

      material%base_curve = 0
      do i = 1, material%curve_count
         if (material%curves(i)%kind == 'BASE') then
            if (material%base_curve /= 0) call dlib_error('duplicate BASE curve in MATERIAL')
            material%base_curve = i
         end if
      end do
      if (material%base_curve == 0) call dlib_error('BASE curve is missing from MATERIAL')

      ! Reject duplicate curves: same ROD label, or same kind with the same branch keys.
      do i = 1, material%curve_count
         do j = i + 1, material%curve_count
            associate (a => material%curves(i), b => material%curves(j))
               if (a%kind /= b%kind) cycle
               if (a%kind == 'ROD') then
                  if (a%label == b%label) call dlib_error('duplicate ROD curve in MATERIAL')
               else if (a%nkey == b%nkey) then
                  if (all(abs(a%key(1:a%nkey) - b%key(1:b%nkey)) <= key_tolerance)) &
                     call dlib_error('duplicate branch curve key in MATERIAL')
               end if
            end associate
         end do
      end do

      call build_material_lookup(material)

   end subroutine read_material

   !******************************************************************************!

   subroutine build_material_lookup(material)

      ! Purpose: To build, for each of the six branch families, the sorted list of branch
      !          keys and their curves. The reference condition is a point with curve 0
      !          (no delta) unless a branch curve sits exactly at the reference key.

      type(dlib_material), intent(inout) :: material
      integer :: family, i, j, count_points, moved_curve
      real(dp) :: reference_key, moved_key

      allocate(material%family_point_curve(material%curve_count + 1, 6))
      allocate(material%family_point_key(material%curve_count + 1, 6))
      material%family_point_count = 0
      do family = 1, 6
         select case (family)
          case (1, 4)
            reference_key = material%reference_boron
          case (2, 5)
            reference_key = material%reference_moderator_temperature
          case (3, 6)
            reference_key = material%reference_fuel_temperature
         end select

         associate (point_curve => material%family_point_curve(:, family), &
            point_key => material%family_point_key(:, family))
            count_points = 1
            point_curve(1) = 0
            point_key(1) = reference_key
            do i = 1, material%curve_count
               if (material%curves(i)%kind /= family_names(family)) cycle
               do j = 1, count_points
                  if (abs(material%curves(i)%key(1) - point_key(j)) <= key_tolerance) exit
               end do
               if (j <= count_points) then
                  ! Key already present (only the reference point may be overwritten).
                  if (point_curve(j) /= 0) call dlib_error('duplicate branch curve key in MATERIAL')
               else
                  count_points = count_points + 1
               end if
               point_curve(j) = i
               point_key(j) = material%curves(i)%key(1)
            end do
            material%family_point_count(family) = count_points

            ! Insertion sort by key
            do i = 2, count_points
               moved_curve = point_curve(i)
               moved_key = point_key(i)
               j = i - 1
               do while (j >= 1)
                  if (point_key(j) <= moved_key) exit
                  point_curve(j + 1) = point_curve(j)
                  point_key(j + 1) = point_key(j)
                  j = j - 1
               end do
               point_curve(j + 1) = moved_curve
               point_key(j + 1) = moved_key
            end do
         end associate
      end do

      call build_interaction_lookup(material)
      material%has_reflector_interactions = material%interaction_count > 0

   end subroutine build_material_lookup

   !******************************************************************************!

   subroutine build_interaction_lookup(material)

      ! Purpose: To index the REFLECTOR_INTERACTION curves on a 6-D grid of sorted axis
      !          values (fuel temp., hist. fuel temp., mod. temp., hist. mod. temp.,
      !          boron, hist. boron) and sort them by axis-index tuple for binary search

      type(dlib_material), intent(inout) :: material

      integer :: i, d, axis_index, k, new_index, curve_index
      integer, dimension(6) :: temporary_count
      real(dp), dimension(:, :), allocatable :: temporary_axes
      real(dp) :: distance, best_distance

      material%interaction_count = &
         count(material%curves(1:material%curve_count)%kind == 'REFLECTOR_INTERACTION')
      if (material%interaction_count == 0) return

      allocate(material%interaction_curve(material%interaction_count))
      allocate(material%interaction_axis_index(6, material%interaction_count))
      allocate(temporary_axes(material%interaction_count, 6))
      temporary_count = 0
      k = 0
      do i = 1, material%curve_count
         if (material%curves(i)%kind /= 'REFLECTOR_INTERACTION') cycle
         k = k + 1
         material%interaction_curve(k) = i
         do d = 1, 6
            axis_index = 0
            do new_index = 1, temporary_count(d)
               if (abs(temporary_axes(new_index, d) - material%curves(i)%key(d)) <= key_tolerance) then
                  axis_index = new_index
                  exit
               end if
            end do
            if (axis_index == 0) then
               temporary_count(d) = temporary_count(d) + 1
               axis_index = temporary_count(d)
               temporary_axes(axis_index, d) = material%curves(i)%key(d)
            end if
            material%interaction_axis_index(d, k) = axis_index
         end do
      end do

      do d = 1, 6
         call sort_axis(temporary_axes(:, d), temporary_count(d))
      end do
      material%interaction_axis_count = temporary_count
      allocate(material%interaction_axes(maxval(temporary_count), 6))
      material%interaction_axes = 0._dp
      do d = 1, 6
         material%interaction_axes(1:temporary_count(d), d) = temporary_axes(1:temporary_count(d), d)
      end do
      deallocate(temporary_axes)

      ! Map each curve's original key to the sorted axis index. Choose the first
      ! axis within tolerance, matching the runtime bracketing convention.
      do i = 1, material%interaction_count
         do d = 1, 6
            axis_index = 0
            best_distance = huge(best_distance)
            do new_index = 1, temporary_count(d)
               distance = abs(material%interaction_axes(new_index, d) - &
                  material%curves(material%interaction_curve(i))%key(d))
               if (distance <= key_tolerance .and. distance < best_distance) then
                  axis_index = new_index
                  best_distance = distance
               end if
            end do
            if (axis_index == 0) call dlib_error('could not index REFLECTOR_INTERACTION curve key')
            material%interaction_axis_index(d, i) = axis_index
         end do
      end do

      ! Dimensions d and k are tied when every curve has equal keys on both (e.g. a
      ! library generated with history = current conditions).
      material%interaction_tied = .false.
      do d = 1, 6
         do k = 1, 6
            material%interaction_tied(d, k) = .true.
            do i = 1, material%interaction_count
               curve_index = material%interaction_curve(i)
               if (abs(material%curves(curve_index)%key(d) - material%curves(curve_index)%key(k)) > &
                  key_tolerance) then
                  material%interaction_tied(d, k) = .false.
                  exit
               end if
            end do
         end do
      end do

      material%interaction_order = [(i, i = 1, material%interaction_count)]
      call sort_interaction_order(material, material%interaction_order, 1, material%interaction_count)

   end subroutine build_interaction_lookup

   !******************************************************************************!

   subroutine read_curve(unit, header, material)

      ! Purpose: To read one CURVE ... END_CURVE block and append it to material

      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      integer, intent(in) :: unit
      character(len = *), intent(in) :: header
      type(dlib_material), intent(inout) :: material

      integer :: ios, npoints, i, f
      type(dlib_curve) :: curve
      character(len = 4096) :: line
      character(len = 64) :: keyword, mode

      mode = ''
      read(header, *, iostat = ios) keyword, curve%kind
      if (ios /= 0) call dlib_error('invalid CURVE entry')
      select case (trim(curve%kind))
       case ('BASE')
         read(header, *, iostat = ios) keyword, curve%kind, mode
         if (ios /= 0 .or. trim(mode) /= 'ABSOLUTE') call dlib_error('BASE curve must be ABSOLUTE')
       case ('CURRENT_BORON', 'CURRENT_MODERATOR_TEMPERATURE', 'CURRENT_FUEL_TEMPERATURE', &
          'HISTORY_BORON', 'HISTORY_MODERATOR_TEMPERATURE', 'HISTORY_FUEL_TEMPERATURE')
         curve%nkey = 1
         read(header, *, iostat = ios) keyword, curve%kind, curve%key(1), mode
         if (ios /= 0 .or. trim(mode) /= 'DELTA') call dlib_error('branch curves must be DELTA curves')
       case ('ROD')
         read(header, *, iostat = ios) keyword, curve%kind, curve%label, mode
         if (ios /= 0 .or. trim(mode) /= 'DELTA') call dlib_error('ROD curves must be DELTA curves')
       case ('REFLECTOR_INTERACTION')
         read(header, *, iostat = ios) keyword, curve%kind, curve%label, &
            (curve%key(i), i = 1, 6), mode
         if (ios /= 0 .or. trim(mode) /= 'DELTA') then
            call dlib_error('REFLECTOR_INTERACTION curves must have six keys and be DELTA curves')
         end if
         if (trim(curve%label) /= 'TFU_HTFU_TMO_HTMO_BOR_HBOR') then
            call dlib_error('unsupported REFLECTOR_INTERACTION key descriptor')
         end if
         curve%nkey = 6
       case default
         call dlib_error('unsupported curve type: ' // trim(curve%kind))
      end select
      if (.not. all(ieee_is_finite(curve%key(1:curve%nkey)))) call dlib_error('curve keys must be finite')

      call next_library_line(unit, line, ios)
      if (ios /= 0) call dlib_error('missing POINTS entry after CURVE')
      npoints = 0
      keyword = ''
      read(line, *, iostat = ios) keyword, npoints
      if (ios /= 0 .or. trim(keyword) /= 'POINTS' .or. npoints < 1) then
         call dlib_error('invalid POINTS entry')
      end if

      allocate(curve%burnup(npoints), curve%values(size(material%field_names), npoints))
      do i = 1, npoints
         call next_library_line(unit, line, ios)
         if (ios /= 0) call dlib_error('unexpected end of file inside CURVE')
         read(line, *, iostat = ios) curve%burnup(i), &
            (curve%values(f, i), f = 1, size(material%field_names))
         if (ios /= 0) call dlib_error('invalid CURVE point or field count')
         if (.not. ieee_is_finite(curve%burnup(i))) call dlib_error('curve burnup must be finite')
         if (curve%burnup(i) < 0._dp) call dlib_error('curve burnup must be nonnegative')
         if (.not. all(ieee_is_finite(curve%values(:, i)))) &
            call dlib_error('CURVE contains a non-finite field value')
      end do
      if (any(curve%burnup(2:npoints) <= curve%burnup(1:npoints - 1))) &
         call dlib_error('curve burnup points must be strictly increasing')

      call next_library_line(unit, line, ios)
      if (ios /= 0) call dlib_error('missing END_CURVE entry')
      read(line, *, iostat = ios) keyword
      if (ios /= 0 .or. trim(keyword) /= 'END_CURVE') call dlib_error('missing END_CURVE entry')
      call append_curve(material, curve)

   end subroutine read_curve

   !******************************************************************************!

   subroutine append_curve(material, curve)

      ! Purpose: To append a curve to material%curves, doubling its capacity when full

      type(dlib_material), intent(inout) :: material
      type(dlib_curve), intent(in) :: curve
      type(dlib_curve), dimension(:), allocatable :: expanded
      integer :: new_capacity

      if (.not. allocated(material%curves)) then
         material%curve_capacity = 4
         allocate(material%curves(material%curve_capacity))
      else if (material%curve_count == material%curve_capacity) then
         new_capacity = max(4, 2 * material%curve_capacity)
         allocate(expanded(new_capacity))
         expanded(1:material%curve_count) = material%curves(1:material%curve_count)
         call move_alloc(expanded, material%curves)
         material%curve_capacity = new_capacity
      end if
      material%curve_count = material%curve_count + 1
      material%curves(material%curve_count) = curve

   end subroutine append_curve

   !******************************************************************************!

   subroutine append_material(material, count)

      ! Purpose: To store a material in library_materials after checking its composition ID is unique

      type(dlib_material), intent(in) :: material
      integer, intent(inout) :: count
      integer :: i

      do i = 1, count
         if (library_materials(i)%composition_id == material%composition_id) then
            call dlib_error('duplicate MATERIAL composition ID in library')
         end if
      end do
      if (count >= size(library_materials)) call dlib_error('MATERIAL count exceeds first-pass count')
      count = count + 1
      library_materials(count) = material

   end subroutine append_material

   !******************************************************************************!

   subroutine next_library_line(unit, line, ios)

      ! Purpose: To read the next non-blank library line with '#' comments removed

      integer, intent(in) :: unit
      character(len = *), intent(out) :: line
      integer, intent(out) :: ios
      integer :: comment_position

      do
         read(unit, '(A)', iostat = ios) line
         if (ios /= 0) return
         comment_position = index(line, '#')
         if (comment_position > 0) line = line(1:comment_position - 1)
         line = trim(adjustl(line))
         if (len_trim(line) > 0) return
      end do

   end subroutine next_library_line

   !******************************************************************************!

   subroutine validate_library_fields()

      ! Purpose: To check FIELDS and fission spectra across materials, locate the fields
      !          used by the XS update and copy them into each curve's compact xs slab

      integer :: m, g, h, i

      do m = 1, size(library_materials)
         associate (names => library_materials(m)%field_names)
            if (size(names) /= size(library_materials(1)%field_names)) &
               call dlib_error('FIELD count differs between MATERIAL entries')
            if (any(names /= library_materials(1)%field_names)) &
               call dlib_error('FIELD ordering differs between MATERIAL entries')
            do i = 1, size(names)
               if (any(names(i + 1:) == names(i))) call dlib_error('duplicate FIELD name in MATERIAL')
            end do
         end associate
      end do

      allocate(index_transport(library_ng), index_siga(library_ng))
      allocate(index_nusigf(library_ng), index_kappa_fission(library_ng), index_adf(library_ng))
      allocate(index_scattering(library_ng, library_ng))
      allocate(xs_field(library_ng * (5 + library_ng)))
      nxs = 0
      do g = 1, library_ng
         index_transport(g) = xs_slot('transport_', g)
         index_siga(g) = xs_slot('siga_', g)
         index_nusigf(g) = xs_slot('nusigf_', g)
         index_kappa_fission(g) = xs_slot('kappa_fission_', g)
         index_adf(g) = xs_slot('adf_', g)
         do h = 1, library_ng
            index_scattering(g, h) = xs_slot('sigs_', g, h)
         end do
      end do

      do m = 1, size(library_materials)
         do i = 1, library_materials(m)%curve_count
            associate (curve => library_materials(m)%curves(i))
               allocate(curve%xs(nxs, size(curve%burnup)))
               curve%xs = curve%values(xs_field(1:nxs), :)
            end associate
         end do
      end do

      do m = 1, size(library_materials)
         if (.not. allocated(library_materials(m)%fission_spectrum)) &
            call dlib_error('FISSION_SPECTRUM is missing from MATERIAL')
         associate (spectrum => library_materials(m)%fission_spectrum)
            if (size(spectrum) /= library_ng) &
               call dlib_error('FISSION_SPECTRUM group count does not match GROUPS')
            if (.not. all_finite(spectrum)) call dlib_error('FISSION_SPECTRUM contains a non-finite value')
            if (any(spectrum < 0._dp)) call dlib_error('FISSION_SPECTRUM cannot contain negative values')
            if (library_materials(m)%is_fuel .and. sum(spectrum) <= 0._dp) &
               call dlib_error('FUEL MATERIAL requires a positive fission spectrum')
         end associate
      end do

   contains

      integer function xs_slot(prefix, g, h)

         ! Purpose: To locate field <prefix><g>[<h>] and give it the next xs slab slot.
         !          Field names are unique, so every required field gets its own slot.

         character(len = *), intent(in) :: prefix
         integer, intent(in) :: g
         integer, intent(in), optional :: h
         character(len = 64) :: field

         if (present(h)) then
            write(field, '(A,I0,I0)') prefix, g, h
         else
            write(field, '(A,I0)') prefix, g
         end if
         nxs = nxs + 1
         xs_field(nxs) = field_location(1, trim(field))
         xs_slot = nxs

      end function xs_slot

   end subroutine validate_library_fields

   !******************************************************************************!

   integer function field_location(material_index, name)

      ! Purpose: To return the FIELDS position of a required field (error if missing)

      integer, intent(in) :: material_index
      character(len = *), intent(in) :: name
      integer :: i

      field_location = 0
      do i = 1, size(library_materials(material_index)%field_names)
         if (trim(library_materials(material_index)%field_names(i)) == trim(name)) then
            field_location = i
            return
         end if
      end do
      call dlib_error('required FIELD is missing: ' // trim(name))

   end function field_location

   !******************************************************************************!

   integer function find_material(composition_id)

      ! Purpose: To return the library material index for a composition ID (0 if absent)

      integer, intent(in) :: composition_id

      integer :: i

      ! A plain loop instead of findloc, which needs gfortran 9 or newer
      find_material = 0
      do i = 1, size(library_materials)
         if (library_materials(i)%composition_id == composition_id) then
            find_material = i
            return
         end if
      end do

   end function find_material

   !******************************************************************************!

   subroutine dlib_xs_updt(xbcon, xftem, xmtem, xbpos)

      ! Purpose: To update node XS from the library for the given boron, fuel and
      !          moderator temperatures and control rod bank positions

      use sdata, only: nnod, ng, mat, sigtr, siga, nuf, sigf, sigs, dc, nb

      real(dp), intent(in) :: xbcon
      real(dp), dimension(:), intent(in) :: xftem, xmtem, xbpos

      integer :: n, g, h, family, material_index, selected_interactions
      integer, dimension(maximum_interaction_corners) :: interaction_indices
      integer, dimension(2, 6) :: family_indices
      real(dp), dimension(maximum_interaction_corners) :: interaction_weights
      real(dp), dimension(6) :: interaction_key
      real(dp), dimension(2, 6) :: family_weights
      real(dp), dimension(6) :: family_query
      real(dp), dimension(:), allocatable :: field_values
      real(dp), dimension(:, :), allocatable :: curve_values
      logical, dimension(:), allocatable :: curve_ready
      real(dp) :: current_fuel_temperature

      if (.not. library_loaded) call dlib_error('library data were not initialized before XS update')
      if (size(xftem) /= nnod .or. size(xmtem) /= nnod) then
         call dlib_error('temperature arrays do not match the node count')
      end if
      if (.not. ieee_finite(xbcon)) call dlib_error('current boron concentration is not finite')
      ! Validate whole arrays once: every procedure using ieee_arithmetic saves and restores
      ! the floating-point environment, which is far too costly per node or per curve.
      if (.not. all_finite(xftem) .or. .not. all_finite(xmtem)) then
         call dlib_error('current node temperature is not finite')
      end if
      if (.not. all_finite(node_history_boron) .or. &
         .not. all_finite(node_history_moderator_temperature) .or. &
         .not. all_finite(node_history_fuel_temperature)) then
         call dlib_error('history condition is not finite')
      end if

      allocate(field_values(nxs), curve_values(nxs, maximum_curve_count))
      allocate(curve_ready(maximum_curve_count))

      do n = 1, nnod
         material_index = mat_to_library(mat(n))
         current_fuel_temperature = xftem(n)
         ! Thermal feedback supplies a coolant-derived ftem even in non-fuel nodes.
         if (.not. library_materials(material_index)%is_fuel) &
            current_fuel_temperature = library_materials(material_index)%reference_fuel_temperature

         selected_interactions = 0
         if (library_materials(material_index)%has_reflector_interactions) then
            interaction_key = [current_fuel_temperature, node_history_fuel_temperature(n), &
               xmtem(n), node_history_moderator_temperature(n), xbcon, node_history_boron(n)]
            call interaction_weights_for_node(material_index, interaction_key, interaction_indices, &
               interaction_weights, selected_interactions)
         end if
         family_query = [xbcon, xmtem(n), current_fuel_temperature, node_history_boron(n), &
            node_history_moderator_temperature(n), node_history_fuel_temperature(n)]
         do family = 1, 6
            call family_weights_for_node(material_index, family, family_query(family), &
               family_indices(:, family), family_weights(:, family))
         end do
         curve_ready = .false.
         call evaluate_fields(material_index, node_burnup(n), family_indices, family_weights, &
            interaction_indices, interaction_weights, selected_interactions, curve_values, &
            curve_ready, field_values)
         do g = 1, ng
            sigtr(n, g) = field_values(index_transport(g))
            siga(n, g) = field_values(index_siga(g))
            nuf(n, g) = field_values(index_nusigf(g))
            sigf(n, g) = field_values(index_kappa_fission(g))
            dc(n, g, :) = field_values(index_adf(g))
            do h = 1, ng
               sigs(n, g, h) = field_values(index_scattering(g, h))
            end do
         end do
      end do

      deallocate(field_values, curve_values, curve_ready)
      if (nb > 0) call apply_dlib_rods(xbpos)

   end subroutine dlib_xs_updt

   !******************************************************************************!

   subroutine evaluate_fields(material_index, burnup, family_indices, family_weights, &
      interaction_indices, interaction_weights, ninteraction, &
      curve_cache, curve_ready, field_values)

      ! Purpose: To sum BASE + weighted branch deltas at the node burnup. When reflector
      !          interaction corners are selected they replace the history-family deltas.

      integer, intent(in) :: material_index, ninteraction
      real(dp), intent(in) :: burnup
      integer, dimension(2, 6), intent(in) :: family_indices
      real(dp), dimension(2, 6), intent(in) :: family_weights
      integer, dimension(:), intent(in) :: interaction_indices
      real(dp), dimension(:), intent(in) :: interaction_weights
      real(dp), dimension(:, :), intent(inout) :: curve_cache
      logical, dimension(:), intent(inout) :: curve_ready
      real(dp), dimension(:), intent(out) :: field_values

      integer :: family, last_family, branch, i, base_curve, curve_index
      real(dp), dimension(size(field_values)) :: correction

      base_curve = library_materials(material_index)%base_curve
      call cached_curve_values(material_index, base_curve, burnup, curve_cache, curve_ready)
      field_values = curve_cache(:, base_curve)

      last_family = 6
      if (ninteraction > 0) last_family = 3
      do family = 1, last_family
         correction = 0._dp
         do branch = 1, 2
            curve_index = family_indices(branch, family)
            if (curve_index == 0) cycle
            call cached_curve_values(material_index, curve_index, burnup, curve_cache, curve_ready)
            correction = correction + family_weights(branch, family) * curve_cache(:, curve_index)
         end do
         field_values = field_values + correction
      end do

      do i = 1, ninteraction
         curve_index = interaction_indices(i)
         call cached_curve_values(material_index, curve_index, burnup, curve_cache, curve_ready)
         field_values = field_values + interaction_weights(i) * curve_cache(:, curve_index)
      end do

   end subroutine evaluate_fields

   !******************************************************************************!

   subroutine cached_curve_values(material_index, curve_index, burnup, curve_cache, curve_ready)

      ! Purpose: To interpolate a curve at the node burnup once per node and cache it

      integer, intent(in) :: material_index, curve_index
      real(dp), intent(in) :: burnup
      real(dp), dimension(:, :), intent(inout) :: curve_cache
      logical, dimension(:), intent(inout) :: curve_ready

      if (curve_ready(curve_index)) return
      call curve_values_at_burnup(material_index, curve_index, burnup, curve_cache(:, curve_index))
      curve_ready(curve_index) = .true.

   end subroutine cached_curve_values

   !******************************************************************************!

   subroutine family_weights_for_node(material_index, family, query_key, indices, weights)

      ! Purpose: To find the (up to two) branch curves of a family bracketing query_key and
      !          their linear weights. Outside the key range, the end segment is extrapolated.
      !          A curve index of 0 is the reference point, which carries no delta.

      integer, intent(in) :: material_index, family
      real(dp), intent(in) :: query_key
      integer, dimension(2), intent(out) :: indices
      real(dp), dimension(2), intent(out) :: weights

      integer :: i, count_points, low

      count_points = library_materials(material_index)%family_point_count(family)
      if (count_points < 1) call dlib_error('branch condition axis is empty')
      associate (point_key => library_materials(material_index)%family_point_key(:, family), &
         point_curve => library_materials(material_index)%family_point_curve(:, family))
         indices = 0
         weights = 0._dp
         do i = 1, count_points
            if (abs(query_key - point_key(i)) <= key_tolerance) then
               indices(1) = point_curve(i)
               weights(1) = 1._dp
               return
            end if
         end do

         if (count_points == 1) then
            indices(1) = point_curve(1)
            weights(1) = 1._dp
            return
         end if

         low = count_points - 1        ! above the last key
         do i = 2, count_points
            if (query_key < point_key(i)) then
               low = i - 1
               exit
            end if
         end do

         indices = point_curve(low:low + 1)
         weights(2) = (query_key - point_key(low)) / (point_key(low + 1) - point_key(low))
         weights(1) = 1._dp - weights(2)
      end associate

   end subroutine family_weights_for_node

   !******************************************************************************!

   subroutine curve_values_at_burnup(material_index, curve_index, burnup, values)

      ! Purpose: To interpolate all xs slab fields of a curve at the given burnup

      integer, intent(in) :: material_index, curve_index
      real(dp), intent(in) :: burnup
      real(dp), dimension(:), intent(out) :: values
      integer :: lower
      real(dp) :: fraction

      call burnup_interval(material_index, curve_index, burnup, lower, fraction)
      associate (xs => library_materials(material_index)%curves(curve_index)%xs)
         if (size(xs, 2) == 1) then
            values = xs(:, 1)
         else
            values = xs(:, lower) + fraction * (xs(:, lower + 1) - xs(:, lower))
         end if
      end associate

   end subroutine curve_values_at_burnup

   !******************************************************************************!

   subroutine burnup_interval(material_index, curve_index, burnup, lower, fraction)

      ! Purpose: To find the burnup segment [lower, lower+1] of a curve and the fraction
      !          along it. Burnup below the first point is clamped; above the last point it
      !          is extrapolated from the last segment (fraction > 1) up to
      !          burnup_extrapolation_limit.

      integer, intent(in) :: material_index, curve_index
      real(dp), intent(in) :: burnup
      integer, intent(out) :: lower
      real(dp), intent(out) :: fraction

      integer :: npoints, i
      real(dp) :: query_burnup

      associate (points => library_materials(material_index)%curves(curve_index)%burnup)
         npoints = size(points)
         ! Written so that NaN fails the test too; avoids a costly ieee_arithmetic call per curve.
         if (.not. (burnup >= points(1) - burnup_tolerance .and. &
            burnup <= points(npoints) + burnup_extrapolation_limit + burnup_tolerance)) then
            call dlib_error('requested burnup is outside a DLIB curve range')
         end if
         query_burnup = max(points(1), min(burnup, points(npoints) + burnup_extrapolation_limit))
         lower = 1
         fraction = 0._dp
         if (npoints == 1) return

         lower = npoints - 1        ! at or above the last point
         do i = 2, npoints
            if (query_burnup <= points(i)) then
               lower = i - 1
               exit
            end if
         end do
         fraction = (query_burnup - points(lower)) / (points(lower + 1) - points(lower))
      end associate

   end subroutine burnup_interval

   !******************************************************************************!

   subroutine interaction_weights_for_node(material_index, query, indices, weights, nselected)

      ! Purpose: To select the REFLECTOR_INTERACTION curves and weights for a node: the
      !          single curve matching query exactly, otherwise the corners of the
      !          multilinear interpolation cell around query. Only dimensions that need
      !          interpolation are active; tied dimensions (see build_interaction_lookup)
      !          with equal query values move together as one.

      integer, intent(in) :: material_index
      real(dp), dimension(6), intent(in) :: query
      integer, dimension(:), intent(out) :: indices
      real(dp), dimension(:), intent(out) :: weights
      integer, intent(out) :: nselected

      integer :: i, j, d, nactive, mask, bit, curve_index, tied_dimension, axis_matches
      integer, dimension(6) :: active, group_rep, lower_index, upper_index, target_index
      real(dp), dimension(6) :: fraction
      real(dp) :: weight, axis_limit
      logical :: unique_axis_tuple

      nselected = 0
      associate (material => library_materials(material_index))
         ! Fast path: query lies on exactly one axis point in every dimension.
         unique_axis_tuple = .true.
         do d = 1, 6
            axis_matches = 0
            do i = 1, material%interaction_axis_count(d)
               axis_limit = 2._dp * key_tolerance + epsilon(1._dp) * &
                  max(1._dp, abs(material%interaction_axes(i, d)), abs(query(d)))
               if (abs(material%interaction_axes(i, d) - query(d)) <= axis_limit) then
                  axis_matches = axis_matches + 1
                  target_index(d) = i
               end if
            end do
            if (axis_matches /= 1) unique_axis_tuple = .false.
         end do
         if (unique_axis_tuple) then
            curve_index = find_interaction_corner(material_index, target_index)
            if (curve_index > 0) then
               if (all(abs(material%curves(curve_index)%key - query) <= key_tolerance)) then
                  call select_single(curve_index)
                  return
               end if
            end if
         end if

         ! Retain the original file-order check when tolerance neighborhoods overlap
         ! or a clustered axis does not identify a unique exact state.
         do i = 1, material%interaction_count
            curve_index = material%interaction_curve(i)
            if (all(abs(material%curves(curve_index)%key - query) <= key_tolerance)) then
               call select_single(curve_index)
               return
            end if
         end do

         do d = 1, 6
            call bracket_axis(material%interaction_axes(:, d), material%interaction_axis_count(d), &
               query(d), lower_index(d), upper_index(d), fraction(d))
         end do

         ! Active dimensions are those bracketed by two distinct axis points.
         nactive = 0
         group_rep = 0
         do d = 1, 6
            if (upper_index(d) == lower_index(d)) cycle
            tied_dimension = 0
            do bit = 1, nactive
               j = active(bit)
               if (abs(query(d) - query(j)) > key_tolerance) cycle
               if (material%interaction_tied(d, j)) then
                  tied_dimension = j
                  exit
               end if
            end do
            if (tied_dimension > 0) then
               group_rep(d) = tied_dimension
            else
               nactive = nactive + 1
               active(nactive) = d
               group_rep(d) = d
            end if
         end do
      end associate

      ! Each bit of mask picks the lower (0) or upper (1) point of one active dimension.
      do mask = 0, 2**nactive - 1
         target_index = lower_index
         weight = 1._dp
         do bit = 1, nactive
            d = active(bit)
            if (btest(mask, bit - 1)) then
               where (group_rep == d) target_index = upper_index
               weight = weight * fraction(d)
            else
               weight = weight * (1._dp - fraction(d))
            end if
         end do
         if (abs(weight) <= tiny(weight)) cycle

         curve_index = find_interaction_corner(material_index, target_index)
         if (curve_index == 0) &
            call dlib_error('REFLECTOR_INTERACTION data do not form a complete interpolation cell')
         nselected = nselected + 1
         if (nselected > size(indices) .or. nselected > size(weights)) &
            call dlib_error('REFLECTOR_INTERACTION interpolation stencil exceeds 64 corners')
         indices(nselected) = curve_index
         weights(nselected) = weight
      end do

   contains

      subroutine select_single(curve)
         ! Purpose: To select one curve with unit weight
         integer, intent(in) :: curve
         nselected = 1
         indices(1) = curve
         weights(1) = 1._dp
      end subroutine select_single

   end subroutine interaction_weights_for_node

   !******************************************************************************!

   integer function find_interaction_corner(material_index, target_index)

      ! Purpose: To return the REFLECTOR_INTERACTION curve at an axis-index tuple (0 if
      !          none) by binary search over interaction_order, with a linear fallback

      integer, intent(in) :: material_index
      integer, dimension(6), intent(in) :: target_index
      integer :: low, high, middle, record, curve_index, d
      real(dp), dimension(6) :: target_key

      associate (material => library_materials(material_index))
         target_key = [(material%interaction_axes(target_index(d), d), d = 1, 6)]

         low = 1
         high = material%interaction_count
         do while (low <= high)
            middle = (low + high) / 2
            record = material%interaction_order(middle)
            if (all(material%interaction_axis_index(:, record) == target_index)) then
               curve_index = material%interaction_curve(record)
               if (all(abs(material%curves(curve_index)%key - target_key) <= key_tolerance) .and. &
                  .not. has_duplicate_interaction_tuple(material_index, middle)) then
                  find_interaction_corner = curve_index
                  return
               end if
               exit
            else if (integer_tuple_less(material%interaction_axis_index(:, record), target_index)) then
               low = middle + 1
            else
               high = middle - 1
            end if
         end do

         ! Tolerance-clustered axis values can place a curve in an adjacent tuple.
         ! Keep a correctness-preserving fallback for those uncommon boundary cases.
         do record = 1, material%interaction_count
            curve_index = material%interaction_curve(record)
            if (all(abs(material%curves(curve_index)%key - target_key) <= key_tolerance)) then
               find_interaction_corner = curve_index
               return
            end if
         end do
      end associate
      find_interaction_corner = 0

   end function find_interaction_corner

   !******************************************************************************!

   logical function has_duplicate_interaction_tuple(material_index, order_position)

      ! Purpose: To check whether the curve at order_position shares its axis-index tuple
      !          with a neighbour in sorted order (making the binary search ambiguous)

      integer, intent(in) :: material_index, order_position

      has_duplicate_interaction_tuple = .false.
      associate (order => library_materials(material_index)%interaction_order, &
         tuple => library_materials(material_index)%interaction_axis_index)
         if (order_position > 1) has_duplicate_interaction_tuple = &
            all(tuple(:, order(order_position)) == tuple(:, order(order_position - 1)))
         if (has_duplicate_interaction_tuple) return
         if (order_position < size(order)) has_duplicate_interaction_tuple = &
            all(tuple(:, order(order_position)) == tuple(:, order(order_position + 1)))
      end associate

   end function has_duplicate_interaction_tuple

   !******************************************************************************!

   logical function integer_tuple_less(left, right)

      ! Purpose: To compare two integer tuples lexicographically (left < right)

      integer, dimension(:), intent(in) :: left, right
      integer :: d

      integer_tuple_less = .false.
      do d = 1, size(left)
         if (left(d) /= right(d)) then
            integer_tuple_less = left(d) < right(d)
            return
         end if
      end do

   end function integer_tuple_less

   !******************************************************************************!

   recursive subroutine sort_interaction_order(material, order, left, right)

      ! Purpose: To quicksort order(left:right) by the curves' axis-index tuples

      type(dlib_material), intent(in) :: material
      integer, dimension(:), intent(inout) :: order
      integer, intent(in) :: left, right
      integer :: i, j, temporary
      integer, dimension(6) :: pivot

      if (left >= right) return
      pivot = material%interaction_axis_index(:, order((left + right) / 2))
      i = left
      j = right
      do
         do while (i <= right)
            if (.not. integer_tuple_less(material%interaction_axis_index(:, order(i)), pivot)) exit
            i = i + 1
         end do
         do while (j >= left)
            if (.not. integer_tuple_less(pivot, material%interaction_axis_index(:, order(j)))) exit
            j = j - 1
         end do
         if (i > j) exit
         temporary = order(i)
         order(i) = order(j)
         order(j) = temporary
         i = i + 1
         j = j - 1
      end do
      if (left < j) call sort_interaction_order(material, order, left, j)
      if (i < right) call sort_interaction_order(material, order, i, right)

   end subroutine sort_interaction_order

   !******************************************************************************!

   subroutine sort_axis(axis, n)

      ! Purpose: To sort axis(1:n) in ascending order (insertion sort; axes are short)

      real(dp), dimension(:), intent(inout) :: axis
      integer, intent(in) :: n
      integer :: i, j
      real(dp) :: value

      do i = 2, n
         value = axis(i)
         j = i - 1
         do while (j >= 1)
            if (axis(j) <= value) exit
            axis(j + 1) = axis(j)
            j = j - 1
         end do
         axis(j + 1) = value
      end do

   end subroutine sort_axis

   !******************************************************************************!

   subroutine bracket_axis(axis, n, query, lower, upper, fraction)

      ! Purpose: To bracket query on a sorted interaction axis. lower = upper when query
      !          is within key_tolerance of a point (or the axis has one point); otherwise
      !          the enclosing segment, or the end segment for linear extrapolation.
      !          Axis points are more than key_tolerance apart (build_interaction_lookup).

      real(dp), dimension(:), intent(in) :: axis
      integer, intent(in) :: n
      real(dp), intent(in) :: query        ! finite: validated by dlib_xs_updt
      integer, intent(out) :: lower, upper
      real(dp), intent(out) :: fraction
      integer :: i

      if (n < 1) call dlib_error('empty REFLECTOR_INTERACTION axis')
      fraction = 0._dp
      do i = 1, n
         if (abs(query - axis(i)) <= key_tolerance) then
            lower = i
            upper = i
            return
         end if
      end do
      if (n == 1) then
         lower = 1
         upper = 1
         return
      end if

      upper = n        ! above the last point
      do i = 2, n
         if (query < axis(i)) then
            upper = i
            exit
         end if
      end do
      lower = upper - 1
      fraction = (query - axis(lower)) / (axis(upper) - axis(lower))

   end subroutine bracket_axis

   !******************************************************************************!

   subroutine apply_dlib_rods(bpos)

      ! Purpose: To add ROD curve deltas to rodded fuel nodes. Nodes fully below the rod
      !          tip get the whole delta; the node containing the tip gets it in
      !          proportion to its rodded fraction.

      use sdata, only: nxx, nyy, nzz, xyz, zdel, fbmap, coreh, pos0, ssize, mat

      real(dp), dimension(:), intent(in) :: bpos
      integer :: i, j, k, bank, node, material_index, rod_curve
      real(dp) :: inserted_length, depth, fraction
      logical :: tip_node
      character(len = 64) :: bank_label

      do j = 1, nyy
         do i = 1, nxx
            bank = fbmap(i, j)
            if (bank <= 0) cycle
            if (bank > size(bpos)) call dlib_error('control rod map references an invalid bank')
            write(bank_label, '(A,I0)') 'CR', bank
            inserted_length = coreh - pos0 - bpos(bank) * ssize   ! measured from the core top
            depth = 0._dp                                          ! top of node k from the core top
            do k = nzz, 1, -1
               node = xyz(i, j, k)
               tip_node = inserted_length >= depth .and. inserted_length <= depth + zdel(k)
               fraction = 1._dp
               if (tip_node) fraction = (inserted_length - depth) / zdel(k)
               material_index = mat_to_library(mat(node))
               if (fraction > 0._dp .and. library_materials(material_index)%is_fuel) then
                  rod_curve = find_rod_curve(material_index, trim(bank_label))
                  if (rod_curve == 0) call dlib_error('rod curve ' // trim(bank_label) // &
                     ' is missing for a rodded material')
                  call add_rod_delta(node, material_index, rod_curve, fraction)
               end if
               if (tip_node) exit
               depth = depth + zdel(k)
            end do
         end do
      end do

   end subroutine apply_dlib_rods

   !******************************************************************************!

   integer function find_rod_curve(material_index, bank_label)

      ! Purpose: To return the ROD curve labelled bank_label (e.g. CR2), or the only ROD
      !          curve if the material has just one; 0 if none applies

      integer, intent(in) :: material_index
      character(len = *), intent(in) :: bank_label
      integer :: i, rod_curves, only_curve

      find_rod_curve = 0
      rod_curves = 0
      only_curve = 0
      do i = 1, library_materials(material_index)%curve_count
         associate (curve => library_materials(material_index)%curves(i))
            if (curve%kind /= 'ROD') cycle
            if (trim(curve%label) == trim(bank_label)) then
               find_rod_curve = i
               return
            end if
         end associate
         rod_curves = rod_curves + 1
         only_curve = i
      end do
      ! CASMO can store one generic rod branch as CR1 while KOMODO has several core banks.
      if (rod_curves == 1) find_rod_curve = only_curve

   end function find_rod_curve

   !******************************************************************************!

   subroutine add_rod_delta(node, material_index, curve_index, fraction)

      ! Purpose: To add fraction times a ROD curve delta to the XS of one node

      use sdata, only: ng, sigtr, siga, nuf, sigf, sigs, dc

      integer, intent(in) :: node, material_index, curve_index
      real(dp), intent(in) :: fraction
      integer :: g, h
      real(dp), dimension(nxs) :: delta

      call curve_values_at_burnup(material_index, curve_index, node_burnup(node), delta)
      do g = 1, ng
         sigtr(node, g) = sigtr(node, g) + fraction * delta(index_transport(g))
         siga(node, g) = siga(node, g) + fraction * delta(index_siga(g))
         nuf(node, g) = nuf(node, g) + fraction * delta(index_nusigf(g))
         sigf(node, g) = sigf(node, g) + fraction * delta(index_kappa_fission(g))
         dc(node, g, :) = dc(node, g, :) + fraction * delta(index_adf(g))
         do h = 1, ng
            sigs(node, g, h) = sigs(node, g, h) + fraction * delta(index_scattering(g, h))
         end do
      end do

   end subroutine add_rod_delta

   !******************************************************************************!

   integer function library_index(material_id)

      ! Purpose: To return the library material index of a KOMODO material ID after
      !          checking the library is loaded and the ID is mapped

      integer, intent(in) :: material_id

      if (.not. library_loaded) call dlib_error('library data are not initialized')
      if (material_id < 1 .or. material_id > size(mat_to_library)) &
         call dlib_error('material ID is outside the DLIB mapping')
      library_index = mat_to_library(material_id)

   end function library_index

   !******************************************************************************!

   logical function dlib_is_fuel(material_id)

      ! Purpose: To tell whether a KOMODO material is a FUEL library material

      integer, intent(in) :: material_id

      dlib_is_fuel = library_materials(library_index(material_id))%is_fuel

   end function dlib_is_fuel

   !******************************************************************************!

   real(dp) function dlib_get_hm_density(material_id)

      ! Purpose: To return the heavy-metal smeared density (kg/m3) of a KOMODO material

      integer, intent(in) :: material_id

      dlib_get_hm_density = library_materials(library_index(material_id))%hm_smeared_density

   end function dlib_get_hm_density

   !******************************************************************************!

   subroutine dlib_get_material_name(material_id, name)

      ! Purpose: To return the library composition name of a KOMODO material

      integer, intent(in) :: material_id
      character(len = *), intent(out) :: name

      name = library_materials(library_index(material_id))%name

   end subroutine dlib_get_material_name

   !******************************************************************************!

   subroutine dlib_get_node_burnup(burnup)

      ! Purpose: To return the node burnup (MWd/kgHM)

      real(dp), dimension(:), intent(out) :: burnup

      if (.not. library_loaded) call dlib_error('library data are not initialized')
      if (size(burnup) /= size(node_burnup)) call dlib_error('node burnup array has the wrong size')
      burnup = node_burnup

   end subroutine dlib_get_node_burnup

   !******************************************************************************!

   subroutine dlib_get_node_history(history_boron, history_moderator_temperature, history_fuel_temperature)

      ! Purpose: To return the node burnup-averaged history conditions

      real(dp), dimension(:), intent(out) :: history_boron
      real(dp), dimension(:), intent(out) :: history_moderator_temperature
      real(dp), dimension(:), intent(out) :: history_fuel_temperature

      if (.not. library_loaded) call dlib_error('library data are not initialized')
      if (size(history_boron) /= size(node_history_boron) .or. &
         size(history_moderator_temperature) /= size(node_history_moderator_temperature) .or. &
         size(history_fuel_temperature) /= size(node_history_fuel_temperature)) then
         call dlib_error('node history arrays have the wrong size')
      end if
      history_boron = node_history_boron
      history_moderator_temperature = node_history_moderator_temperature
      history_fuel_temperature = node_history_fuel_temperature

   end subroutine dlib_get_node_history

   !******************************************************************************!

   subroutine dlib_set_node_state(burnup, history_boron, history_moderator_temperature, &
      history_fuel_temperature)

      ! Purpose: To replace node burnup and history conditions (after refuel shuffling)

      real(dp), dimension(:), intent(in) :: burnup, history_boron
      real(dp), dimension(:), intent(in) :: history_moderator_temperature, history_fuel_temperature

      if (.not. library_loaded) call dlib_error('library data are not initialized')
      if (size(burnup) /= size(node_burnup) .or. size(history_boron) /= size(node_burnup) .or. &
         size(history_moderator_temperature) /= size(node_burnup) .or. &
         size(history_fuel_temperature) /= size(node_burnup)) then
         call dlib_error('replacement node-state arrays have the wrong size')
      end if
      if (.not. all_finite(burnup) .or. any(burnup < 0._dp) .or. .not. all_finite(history_boron) .or. &
         .not. all_finite(history_moderator_temperature) .or. &
         .not. all_finite(history_fuel_temperature)) then
         call dlib_error('replacement node state contains invalid values')
      end if
      node_burnup = burnup
      node_history_boron = history_boron
      node_history_moderator_temperature = history_moderator_temperature
      node_history_fuel_temperature = history_fuel_temperature

   end subroutine dlib_set_node_state

   !******************************************************************************!

   subroutine dlib_update_node_history(burnup, current_boron, current_ftem, current_mtem)

      ! Purpose: To advance node burnup and update the burnup-weighted averages of boron,
      !          moderator and fuel temperature over the burnup increment

      real(dp), dimension(:), intent(in) :: burnup
      real(dp), intent(in) :: current_boron
      real(dp), dimension(:), intent(in) :: current_ftem, current_mtem
      integer :: n
      real(dp) :: burnup_increment, previous_burnup

      if (.not. library_loaded) call dlib_error('library data are not initialized')
      if (size(burnup) /= size(node_burnup)) call dlib_error('node burnup array has the wrong size')
      if (size(current_ftem) /= size(node_burnup) .or. size(current_mtem) /= size(node_burnup)) then
         call dlib_error('history temperature arrays do not match the node count')
      end if
      if (.not. ieee_finite(current_boron)) call dlib_error('current boron concentration is not finite')
      ! Validate whole arrays (see dlib_xs_updt): ieee_arithmetic calls are too costly per node.
      if (.not. all_finite(burnup) .or. any(burnup < 0._dp) .or. any(burnup < node_burnup)) then
         call dlib_error('node burnup must be finite, nonnegative, and nondecreasing')
      end if
      if (.not. all_finite(current_ftem) .or. .not. all_finite(current_mtem)) then
         call dlib_error('current node temperature is not finite')
      end if

      do n = 1, size(burnup)
         previous_burnup = node_burnup(n)
         burnup_increment = burnup(n) - previous_burnup
         if (burnup_increment > 0._dp) then
            ! The initial burnup contributes its reference condition to this average.
            node_history_boron(n) = (previous_burnup * node_history_boron(n) + &
               burnup_increment * current_boron) / burnup(n)
            node_history_moderator_temperature(n) = &
               (previous_burnup * node_history_moderator_temperature(n) + &
               burnup_increment * current_mtem(n)) / burnup(n)
            node_history_fuel_temperature(n) = &
               (previous_burnup * node_history_fuel_temperature(n) + &
               burnup_increment * current_ftem(n)) / burnup(n)
         end if
         node_burnup(n) = burnup(n)
      end do
      if (.not. all_finite(node_history_boron) .or. &
         .not. all_finite(node_history_moderator_temperature) .or. &
         .not. all_finite(node_history_fuel_temperature)) then
         call dlib_error('updated history condition is not finite')
      end if

   end subroutine dlib_update_node_history

   !******************************************************************************!

   logical function ieee_finite(value)

      ! Purpose: To test one value for finiteness. Note: any procedure using ieee_arithmetic
      !          saves/restores the FP environment, so avoid calling this in hot loops.

      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      real(dp), intent(in) :: value

      ieee_finite = ieee_is_finite(value)

   end function ieee_finite

   !******************************************************************************!

   logical function all_finite(values)

      ! Purpose: To test a whole array for finiteness with one FP-environment save/restore

      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      real(dp), dimension(:), intent(in) :: values

      all_finite = all(ieee_is_finite(values))

   end function all_finite

   !******************************************************************************!

   subroutine dlib_error(error_text)

      ! Purpose: To report a %DLIB error to the output file and screen, then stop

      character(len = *), intent(in) :: error_text

      write(ounit, *) '   ERROR: %DLIB ', trim(error_text)
      write(*, *) '   ERROR: %DLIB ', trim(error_text)
      stop

   end subroutine dlib_error

end module dlib
