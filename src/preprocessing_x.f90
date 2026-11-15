module preprocessing_x

    use tools
    use basisfunctions

    implicit none
    ! integer, parameter :: dp = kind(1.0d0)

    ! include 'mpif.h'

    

    contains



  subroutine read_bands_input(filename, cell, layers, mesh_grid, nat, symbols, pos, &
      do_passivation, &
      dgr_fem, N_gauss, feast_M0, feast_Emin, feast_Emax, &
      k_mode, nk_path_nodes, k_path_xyz, k_path_npts, nonlocal_exchange)
  
      implicit none
    
      character(len=*), intent(in) :: filename
      double precision, intent(out) :: cell(3,3)
      integer, intent(out) :: layers(3)
      integer, intent(out) :: mesh_grid(3)
      integer, intent(out) :: nat
      character(len=2), allocatable, intent(out) :: symbols(:)
      double precision, allocatable, intent(out) :: pos(:,:)
    
      logical, intent(out), optional :: do_passivation
    
      character(len=*), intent(out), optional :: dgr_fem
      character(len=*), intent(out), optional :: N_gauss
      integer, intent(out), optional :: feast_M0
      double precision, intent(out), optional :: feast_Emin, feast_Emax
    
      character(len=*), intent(out), optional :: k_mode
      integer, intent(out), optional :: nk_path_nodes
      double precision, allocatable, intent(out), optional :: k_path_xyz(:,:)
      integer, allocatable, intent(out), optional :: k_path_npts(:)
      logical, intent(out), optional :: nonlocal_exchange
    
      integer :: ios, unit
      integer :: i, count_atoms
      character(len=512) :: line, line_clean
      logical :: in_atoms
      logical :: found_cell, found_layers, found_atoms, found_mesh_grid
      logical :: found_kpoints
    
      logical :: do_passivation_loc, nonlocal_exchange_loc
    
      character(len=32) :: dgr_fem_loc, N_gauss_loc
      integer :: feast_M0_loc
      double precision :: feast_Emin_loc, feast_Emax_loc
    
      character(len=32) :: k_mode_loc
      integer :: nk_path_nodes_loc
      double precision, allocatable :: k_path_xyz_loc(:,:)
      integer, allocatable :: k_path_npts_loc(:)
    
      nat = 0
      cell = 0.0d0
      layers = 0
      mesh_grid = 0
    
      do_passivation_loc = .true.
      nonlocal_exchange_loc = .false.
    
      dgr_fem_loc    = 'p2'
      N_gauss_loc    = 'default'
      feast_M0_loc   = 20
      feast_Emin_loc = -50.0d0
      feast_Emax_loc =  0.05d0
    
      k_mode_loc = ''
      nk_path_nodes_loc = 0
      found_kpoints = .false.
    
      found_cell      = .false.
      found_layers    = .false.
      found_atoms     = .false.
      found_mesh_grid = .false.
    
      if (allocated(k_path_xyz_loc)) deallocate(k_path_xyz_loc)
      if (allocated(k_path_npts_loc)) deallocate(k_path_npts_loc)
    
      unit = 10
      open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot open input file ', trim(filename)//'.bands.in'
        stop
      end if
    
      in_atoms = .false.
      count_atoms = 0
    
      ! ============================================================
      ! First pass: read sections, count atoms, optional parameters
      ! ============================================================
      do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
    
        call strip_comment(line, line_clean)
        line_clean = adjustl(line_clean)
    
        if (len_trim(line_clean) == 0) cycle
    
        ! scalar optional parameters
        call try_read_logical_param(line_clean, 'DO_PASSIVATION', do_passivation_loc)
        call try_read_logical_param(line_clean, 'NONLOCAL', nonlocal_exchange_loc)
        call try_read_string_param(line_clean, 'dgr_fem', dgr_fem_loc)
        call try_read_string_param(line_clean, 'N_gauss', N_gauss_loc)
        call try_read_int_param   (line_clean, 'feast_M0', feast_M0_loc)
        call try_read_real_param  (line_clean, 'feast_Emin', feast_Emin_loc)
        call try_read_real_param  (line_clean, 'feast_Emax', feast_Emax_loc)
    
        if (index(line_clean, 'CELL_PARAMETERS') == 1) then
          found_cell = .true.
          in_atoms = .false.
          do i = 1, 3
            read(unit, *, iostat=ios) cell(1,i), cell(2,i), cell(3,i)
            if (ios /= 0) then
              print *, 'Error reading CELL_PARAMETERS.'
              stop
            end if
          end do
    
        else if (index(line_clean, 'SUPERCELL_LAYERS') == 1) then
          found_layers = .true.
          in_atoms = .false.
          read(unit, *, iostat=ios) layers(1), layers(2), layers(3)
          if (ios /= 0) then
            print *, 'Error reading SUPERCELL_LAYERS.'
            stop
          end if
    
        else if (index(line_clean, 'BOUNDARY_MESH_GRID') == 1) then
          found_mesh_grid = .true.
          in_atoms = .false.
          read(unit, *, iostat=ios) mesh_grid(1), mesh_grid(2), mesh_grid(3)
          if (ios /= 0) then
            print *, 'Error reading BOUNDARY_MESH_GRID.'
            stop
          end if
    
        else if (index(line_clean, 'K_POINTS') == 1) then
          found_kpoints = .true.
          in_atoms = .false.
    
          call parse_kpoints_header(line_clean, k_mode_loc)
    
          read(unit, *, iostat=ios) nk_path_nodes_loc
          if (ios /= 0) then
            print *, 'Error reading number of K_POINTS nodes.'
            stop
          end if
    
          if (allocated(k_path_xyz_loc)) deallocate(k_path_xyz_loc)
          if (allocated(k_path_npts_loc)) deallocate(k_path_npts_loc)
    
          allocate(k_path_xyz_loc(3, nk_path_nodes_loc))
          allocate(k_path_npts_loc(nk_path_nodes_loc))
    
          do i = 1, nk_path_nodes_loc
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) then
              print *, 'Error reading K_POINTS line ', i
              stop
            end if
    
            call strip_comment(line, line_clean)
            line_clean = adjustl(line_clean)
    
            read(line_clean, *, iostat=ios) k_path_xyz_loc(1,i), k_path_xyz_loc(2,i), &
                                            k_path_xyz_loc(3,i), k_path_npts_loc(i)
            if (ios /= 0) then
              print *, 'Error parsing K_POINTS line: ', trim(line_clean)
              stop
            end if
          end do
    
        else if (index(line_clean, 'ATOMIC_POSITIONS') == 1) then
          found_atoms = .true.
          in_atoms = .true.
    
        else if (index(line_clean, 'IDEAL_COORDINATION') == 1 .or. &
                index(line_clean, 'PASSIVATION_RULES') == 1 .or. &
          index(line_clean, 'DO_PASSIVATION') == 1 .or. &
          index(line_clean, 'NONLOCAL') == 1) then
          in_atoms = .false.
    
        else if (in_atoms) then
          count_atoms = count_atoms + 1
        end if
      end do
    
      close(unit)
    
      if (.not. found_cell) then
        print *, 'Error: CELL_PARAMETERS section not found.'
        stop
      end if
      if (.not. found_layers) then
        print *, 'Error: SUPERCELL_LAYERS section not found.'
        stop
      end if
      if (.not. found_mesh_grid) then
        print *, 'Error: BOUNDARY_MESH_GRID section not found.'
        stop
      end if
      if (.not. found_atoms) then
        print *, 'Error: ATOMIC_POSITIONS section not found.'
        stop
      end if
    
      nat = count_atoms
      if (nat <= 0) then
        print *, 'Error: no atoms found in ATOMIC_POSITIONS.'
        stop
      end if
    
      allocate(symbols(nat))
      allocate(pos(3,nat))
    
      ! ============================================================
      ! Second pass: read atomic positions only
      ! ============================================================
      open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot reopen input file ', trim(filename)//'.bands.in'
        stop
      end if
    
      in_atoms = .false.
      i = 0
    
      do
        read(unit, '(A)', iostat=ios) line
        if (ios /= 0) exit
    
        call strip_comment(line, line_clean)
        line_clean = adjustl(line_clean)
    
        if (len_trim(line_clean) == 0) cycle
    
        if (index(line_clean, 'ATOMIC_POSITIONS') == 1) then
          in_atoms = .true.
          cycle
        end if
    
        if (index(line_clean, 'IDEAL_COORDINATION') == 1 .or. &
            index(line_clean, 'PASSIVATION_RULES') == 1 .or. &
            index(line_clean, 'CELL_PARAMETERS') == 1 .or. &
            index(line_clean, 'SUPERCELL_LAYERS') == 1 .or. &
            index(line_clean, 'BOUNDARY_MESH_GRID') == 1 .or. &
            index(line_clean, 'K_POINTS') == 1 .or. &
            index(line_clean, 'DO_PASSIVATION') == 1 .or. &
            index(line_clean, 'dgr_fem') == 1 .or. &
            index(line_clean, 'N_gauss') == 1 .or. &
            index(line_clean, 'feast_M0') == 1 .or. &
            index(line_clean, 'feast_Emin') == 1 .or. &
            index(line_clean, 'feast_Emax') == 1 .or. &
            index(line_clean, 'NONLOCAL') == 1) then
          in_atoms = .false.
        end if
    
        if (in_atoms) then
          i = i + 1
          read(line_clean, *, iostat=ios) symbols(i), pos(1,i), pos(2,i), pos(3,i)
          if (ios /= 0) then
            print *, 'Error reading atomic position line: ', trim(line_clean)
            stop
          end if
        end if
      end do
    
      close(unit)
    
      if (i /= nat) then
        print *, 'Error: mismatch in number of atoms read.'
        stop
      end if
    
      ! ============================================================
      ! Copy optional outputs
      ! ============================================================
      if (present(do_passivation)) do_passivation = do_passivation_loc
      if (present(nonlocal_exchange)) nonlocal_exchange = nonlocal_exchange_loc
    
      if (present(dgr_fem))    dgr_fem    = trim(dgr_fem_loc)
      if (present(N_gauss))    N_gauss    = trim(N_gauss_loc)
      if (present(feast_M0))   feast_M0   = feast_M0_loc
      if (present(feast_Emin)) feast_Emin = feast_Emin_loc
      if (present(feast_Emax)) feast_Emax = feast_Emax_loc
    
      if (present(k_mode))        k_mode = trim(k_mode_loc)
      if (present(nk_path_nodes)) nk_path_nodes = nk_path_nodes_loc
    
      if (present(k_path_xyz)) then
        if (found_kpoints) then
          allocate(k_path_xyz(3, nk_path_nodes_loc))
          k_path_xyz = k_path_xyz_loc
        else
          allocate(k_path_xyz(3,0))
        end if
      end if
    
      if (present(k_path_npts)) then
        if (found_kpoints) then
          allocate(k_path_npts(nk_path_nodes_loc))
          k_path_npts = k_path_npts_loc
        else
          allocate(k_path_npts(0))
        end if
      end if
    
      if (allocated(k_path_xyz_loc)) deallocate(k_path_xyz_loc)
      if (allocated(k_path_npts_loc)) deallocate(k_path_npts_loc)
  
  end subroutine read_bands_input


  



  subroutine try_read_logical_param(line, key, value)
    implicit none
    character(len=*), intent(in) :: line
    character(len=*), intent(in) :: key
    logical, intent(inout) :: value
  
    integer :: i, j, ios
    character(len=512) :: compact, rhs
  
    ! Remove all spaces from the line
    compact = ''
    j = 0
    do i = 1, len_trim(line)
      if (line(i:i) /= ' ') then
        j = j + 1
        compact(j:j) = line(i:i)
      end if
    end do
  
    if (index(compact, trim(key)//'=') /= 1) return
  
    rhs = compact(len_trim(key)+2:)
    read(rhs, *, iostat=ios) value
  
  end subroutine try_read_logical_param


  ! subroutine parse_kpoints_header(line, k_mode)
  !   implicit none
  !   character(len=*), intent(in) :: line
  !   character(len=*), intent(out) :: k_mode
  
  !   integer :: p
  
  !   k_mode = ''
  !   p = index(line, ' ')
  !   if (p > 0) then
  !     k_mode = adjustl(line(p+1:))
  !   end if
  
  ! end subroutine parse_kpoints_header

  ! subroutine count_kpath_total_points(nk_path_nodes, k_path_npts, Nk)
  !   implicit none
  !   integer, intent(in) :: nk_path_nodes
  !   integer, intent(in) :: k_path_npts(nk_path_nodes)
  !   integer, intent(out) :: Nk
  
  !   Nk = sum(k_path_npts)
  
  ! end subroutine count_kpath_total_points

  ! subroutine build_kpath_fractional(nk_path_nodes, k_path_xyz, k_path_npts, Nk, &
  !   kx_frac, ky_frac, kz_frac)
  !   implicit none
  !   integer, intent(in) :: nk_path_nodes
  !   double precision, intent(in) :: k_path_xyz(3,nk_path_nodes)
  !   integer, intent(in) :: k_path_npts(nk_path_nodes)

  !   integer, intent(out) :: Nk
  !   double precision, allocatable, intent(out) :: kx_frac(:), ky_frac(:), kz_frac(:)

  !   integer :: i, j, idx, nseg
  !   double precision :: t
  !   double precision :: kstart(3), kend(3)

  !   call count_kpath_total_points(nk_path_nodes, k_path_npts, Nk)

  !   allocate(kx_frac(Nk))
  !   allocate(ky_frac(Nk))
  !   allocate(kz_frac(Nk))

  !   idx = 0

  !   do i = 1, nk_path_nodes-1
  !   nseg = k_path_npts(i)
  !   kstart = k_path_xyz(:,i)
  !   kend   = k_path_xyz(:,i+1)

  !   if (nseg <= 0) cycle

  !   do j = 1, nseg
  !   t = dble(j-1) / dble(nseg)
  !   idx = idx + 1
  !   kx_frac(idx) = (1.0d0 - t)*kstart(1) + t*kend(1)
  !   ky_frac(idx) = (1.0d0 - t)*kstart(2) + t*kend(2)
  !   kz_frac(idx) = (1.0d0 - t)*kstart(3) + t*kend(3)
  !   end do
  !   end do

  !   do j = 1, k_path_npts(nk_path_nodes)
  !   idx = idx + 1
  !   kx_frac(idx) = k_path_xyz(1,nk_path_nodes)
  !   ky_frac(idx) = k_path_xyz(2,nk_path_nodes)
  !   kz_frac(idx) = k_path_xyz(3,nk_path_nodes)
  !   end do

  !   if (idx /= Nk) then
  !   print *, 'Error: inconsistent Nk in build_kpath_fractional'
  !   stop
  !   end if

  ! end subroutine build_kpath_fractional

  ! subroutine construct_reciprocal_lattice_au(cell_angstrom, bcell_au, omega_bohr3)
  !   implicit none
  !   double precision, intent(in)  :: cell_angstrom(3,3)
  !   double precision, intent(out) :: bcell_au(3,3)
  !   double precision, intent(out) :: omega_bohr3
  
  !   double precision :: cell_bohr(3,3)
  !   double precision :: a1(3), a2(3), a3(3)
  !   double precision :: c23(3), c31(3), c12(3)
  !   double precision, parameter :: twopi = 6.28318530717958647692d0
  !   double precision, parameter :: ang_to_bohr = 1.889725989d0 ! 1/bohr
    
  
  !   ! Convert real-space lattice from angstrom to bohr
  !   cell_bohr = cell_angstrom * ang_to_bohr
  
  !   a1 = cell_bohr(:,1)
  !   a2 = cell_bohr(:,2)
  !   a3 = cell_bohr(:,3)
  
  !   call cross_product(a2, a3, c23)
  !   call cross_product(a3, a1, c31)
  !   call cross_product(a1, a2, c12)
  
  !   omega_bohr3 = dot_product(a1, c23)
  
  !   if (abs(omega_bohr3) < 1.0d-14) then
  !     print *, 'Error: cell volume is zero in construct_reciprocal_lattice_au'
  !     stop
  !   end if
  
  !   bcell_au(:,1) = twopi * c23 / omega_bohr3
  !   bcell_au(:,2) = twopi * c31 / omega_bohr3
  !   bcell_au(:,3) = twopi * c12 / omega_bohr3
  
  ! end subroutine construct_reciprocal_lattice_au

  ! subroutine convert_kpath_to_cartesian_au(bcell_au, Nk, kx_frac, ky_frac, kz_frac, &
  !   kx, ky, kz)
  !   implicit none
  !   double precision, intent(in) :: bcell_au(3,3)
  !   integer, intent(in) :: Nk
  !   double precision, intent(in) :: kx_frac(Nk), ky_frac(Nk), kz_frac(Nk)
  !   double precision, allocatable, intent(out) :: kx(:), ky(:), kz(:)

  !   integer :: i
  !   double precision :: kfrac(3), kcart(3)

  !   allocate(kx(Nk))
  !   allocate(ky(Nk))
  !   allocate(kz(Nk))

  !   do i = 1, Nk
  !   kfrac(1) = kx_frac(i)
  !   kfrac(2) = ky_frac(i)
  !   kfrac(3) = kz_frac(i)

  !   kcart = matmul(bcell_au, kfrac)

  !   kx(i) = kcart(1)
  !   ky(i) = kcart(2)
  !   kz(i) = kcart(3)
  !   end do

  ! end subroutine convert_kpath_to_cartesian_au

  ! subroutine build_kpath_cartesian_au(cell, nk_path_nodes, k_path_xyz, k_path_npts, Nk, kx, ky, kz)
  !   implicit none
  !   double precision, intent(in) :: cell(3,3)
  !   integer, intent(in) :: nk_path_nodes
  !   double precision, intent(in) :: k_path_xyz(3,nk_path_nodes)
  !   integer, intent(in) :: k_path_npts(nk_path_nodes)
  
  !   integer, intent(out) :: Nk
  !   double precision, allocatable, intent(out) :: kx(:), ky(:), kz(:)
  
  !   double precision, allocatable :: kx_frac(:), ky_frac(:), kz_frac(:)
  !   double precision :: bcell_au(3,3), omega_bohr3
  
  !   call build_kpath_fractional(nk_path_nodes, k_path_xyz, k_path_npts, Nk, &
  !                               kx_frac, ky_frac, kz_frac)
  
  !   call construct_reciprocal_lattice_au(cell, bcell_au, omega_bohr3)
  
  !   call convert_kpath_to_cartesian_au(bcell_au, Nk, kx_frac, ky_frac, kz_frac, &
  !                                      kx, ky, kz)
  
  !   deallocate(kx_frac)
  !   deallocate(ky_frac)
  !   deallocate(kz_frac)
  
  ! end subroutine build_kpath_cartesian_au























  subroutine parse_kpoints_header(line, k_mode)
    implicit none
    character(len=*), intent(in) :: line
    character(len=*), intent(out) :: k_mode
  
    integer :: p
  
    k_mode = ''
    p = index(line, ' ')
    if (p > 0) then
      k_mode = adjustl(line(p+1:))
    end if
  
  end subroutine parse_kpoints_header

  subroutine count_kpath_total_points(nk_path_nodes, k_path_npts, Nk)
    implicit none
    integer, intent(in) :: nk_path_nodes
    integer, intent(in) :: k_path_npts(nk_path_nodes)
    integer, intent(out) :: Nk
  
    Nk = sum(k_path_npts)
  
  end subroutine count_kpath_total_points

  subroutine build_kpath_arrays(nk_path_nodes, k_path_xyz, k_path_npts, Nk, kx, ky, kz)
    implicit none
    integer, intent(in) :: nk_path_nodes
    double precision, intent(in) :: k_path_xyz(3,nk_path_nodes)
    integer, intent(in) :: k_path_npts(nk_path_nodes)
  
    integer, intent(out) :: Nk
    double precision, allocatable, intent(out) :: kx(:), ky(:), kz(:)
  
    integer :: i, j, idx, nseg
    double precision :: t
    double precision :: kstart(3), kend(3)
  
    call count_kpath_total_points(nk_path_nodes, k_path_npts, Nk)
  
    allocate(kx(Nk))
    allocate(ky(Nk))
    allocate(kz(Nk))
  
    idx = 0
  
    ! Segments: node i -> node i+1, using k_path_npts(i) points
    do i = 1, nk_path_nodes-1
      nseg = k_path_npts(i)
      kstart = k_path_xyz(:,i)
      kend   = k_path_xyz(:,i+1)
  
      if (nseg <= 0) cycle
  
      do j = 1, nseg
        t = dble(j-1) / dble(nseg)
        idx = idx + 1
        kx(idx) = (1.0d0 - t)*kstart(1) + t*kend(1)
        ky(idx) = (1.0d0 - t)*kstart(2) + t*kend(2)
        kz(idx) = (1.0d0 - t)*kstart(3) + t*kend(3)
      end do
    end do
  
    ! Final node: append exactly k_path_npts(last) times
    do j = 1, k_path_npts(nk_path_nodes)
      idx = idx + 1
      kx(idx) = k_path_xyz(1,nk_path_nodes)
      ky(idx) = k_path_xyz(2,nk_path_nodes)
      kz(idx) = k_path_xyz(3,nk_path_nodes)
    end do
  
    if (idx /= Nk) then
      print *, 'Error: inconsistent Nk in build_kpath_arrays'
      stop
    end if
  
  end subroutine build_kpath_arrays

  subroutine build_reciprocal_lattice(cell, bcell, omega)
    implicit none
    double precision, intent(in)  :: cell(3,3)
    double precision, intent(out) :: bcell(3,3)
    double precision, intent(out) :: omega
  
    double precision :: a1(3), a2(3), a3(3)
    double precision :: c23(3), c31(3), c12(3)
    double precision, parameter :: twopi = 6.28318530717958647692d0
  
    a1 = cell(:,1)
    a2 = cell(:,2)
    a3 = cell(:,3)
  
    call cross_product(a2, a3, c23)
    call cross_product(a3, a1, c31)
    call cross_product(a1, a2, c12)
  
    omega = dot_product(a1, c23)
  
    if (abs(omega) < 1.0d-14) then
      print *, 'Error: cell volume is zero in build_reciprocal_lattice'
      stop
    end if
  
    bcell(:,1) = twopi * c23 / omega
    bcell(:,2) = twopi * c31 / omega
    bcell(:,3) = twopi * c12 / omega
  
  end subroutine build_reciprocal_lattice

  subroutine convert_kpath_to_cartesian(bcell, Nk, kx_frac, ky_frac, kz_frac, &
    kx_cart, ky_cart, kz_cart)
    implicit none
    double precision, intent(in) :: bcell(3,3)
    integer, intent(in) :: Nk
    double precision, intent(in) :: kx_frac(Nk), ky_frac(Nk), kz_frac(Nk)
    double precision, allocatable, intent(out) :: kx_cart(:), ky_cart(:), kz_cart(:)

    integer :: i
    double precision :: kfrac(3), kcart(3)

    allocate(kx_cart(Nk))
    allocate(ky_cart(Nk))
    allocate(kz_cart(Nk))

    do i = 1, Nk
    kfrac(1) = kx_frac(i)
    kfrac(2) = ky_frac(i)
    kfrac(3) = kz_frac(i)

    kcart = matmul(bcell, kfrac)!/2.0d0

    kx_cart(i) = kcart(1)
    ky_cart(i) = kcart(2)
    kz_cart(i) = kcart(3)
    end do

  end subroutine convert_kpath_to_cartesian





  subroutine strip_comment(line_in, line_out)
    implicit none
    character(len=*), intent(in)  :: line_in
    character(len=*), intent(out) :: line_out
  
    integer :: p
  
    line_out = line_in
    p = index(line_out, '!')
    if (p > 0) then
      line_out = line_out(1:p-1)
    end if
  
  end subroutine strip_comment

  subroutine try_read_string_param(line, key, value)
    implicit none
    character(len=*), intent(in) :: line
    character(len=*), intent(in) :: key
    character(len=*), intent(inout) :: value
  
    integer :: i, j, q1, q2
    character(len=512) :: compact, rhs
  
    compact = ''
    j = 0
    do i = 1, len_trim(line)
      if (line(i:i) /= ' ') then
        j = j + 1
        compact(j:j) = line(i:i)
      end if
    end do
  
    if (index(compact, trim(key)//'=') /= 1) return
  
    rhs = compact(len_trim(key)+2:)
    q1 = index(rhs, '''')
    if (q1 <= 0) return
    q2 = index(rhs(q1+1:), '''')
    if (q2 <= 0) return
  
    value = rhs(q1+1:q1+q2-1)
  
  end subroutine try_read_string_param

  subroutine try_read_int_param(line, key, value)
    implicit none
    character(len=*), intent(in) :: line
    character(len=*), intent(in) :: key
    integer, intent(inout) :: value
  
    integer :: i, j, ios
    character(len=512) :: compact, rhs
  
    compact = ''
    j = 0
    do i = 1, len_trim(line)
      if (line(i:i) /= ' ') then
        j = j + 1
        compact(j:j) = line(i:i)
      end if
    end do
  
    if (index(compact, trim(key)//'=') /= 1) return
  
    rhs = compact(len_trim(key)+2:)
    read(rhs, *, iostat=ios) value
  
  end subroutine try_read_int_param

  subroutine try_read_real_param(line, key, value)
    implicit none
    character(len=*), intent(in) :: line
    character(len=*), intent(in) :: key
    double precision, intent(inout) :: value
  
    integer :: i, j, ios
    character(len=512) :: compact, rhs
  
    compact = ''
    j = 0
    do i = 1, len_trim(line)
      if (line(i:i) /= ' ') then
        j = j + 1
        compact(j:j) = line(i:i)
      end if
    end do
  
    if (index(compact, trim(key)//'=') /= 1) return
  
    rhs = compact(len_trim(key)+2:)
    read(rhs, *, iostat=ios) value
  
  end subroutine try_read_real_param
    
    
    subroutine reorder_original_cell_first(cell, layers, nat, nat_sc, symbols_sc, pos_sc)
        implicit none
        double precision, intent(in) :: cell(3,3)
        integer, intent(in) :: layers(3)
        integer, intent(in) :: nat, nat_sc
        character(len=2), intent(inout) :: symbols_sc(nat_sc)
        double precision, intent(inout) :: pos_sc(3,nat_sc)
    
        character(len=2), allocatable :: tmp_sym(:)
        double precision, allocatable :: tmp_pos(:,:)
        integer :: idx, i
        integer :: center_block_start, center_block_end
        integer :: n1, n2, n3, block_index
        integer :: total_blocks
    
        total_blocks = (2*layers(1)+1) * (2*layers(2)+1) * (2*layers(3)+1)
    
        block_index = 0
        center_block_start = -1
    
        do n1 = -layers(1), layers(1)
            do n2 = -layers(2), layers(2)
                do n3 = -layers(3), layers(3)
                    block_index = block_index + 1
                    if (n1 == 0 .and. n2 == 0 .and. n3 == 0) then
                        center_block_start = (block_index - 1)*nat + 1
                    end if
                end do
            end do
        end do
    
        if (center_block_start < 0) return
        center_block_end = center_block_start + nat - 1
    
        allocate(tmp_sym(nat_sc))
        allocate(tmp_pos(3,nat_sc))
    
        idx = 0
    
        ! First: original unit cell atoms
        do i = center_block_start, center_block_end
            idx = idx + 1
            tmp_sym(idx) = symbols_sc(i)
            tmp_pos(:,idx) = pos_sc(:,i)
        end do
    
        ! Then: all remaining atoms
        do i = 1, nat_sc
            if (i < center_block_start .or. i > center_block_end) then
                idx = idx + 1
                tmp_sym(idx) = symbols_sc(i)
                tmp_pos(:,idx) = pos_sc(:,i)
            end if
        end do
    
        symbols_sc = tmp_sym
        pos_sc = tmp_pos
    
        deallocate(tmp_sym)
        deallocate(tmp_pos)
    
    end subroutine reorder_original_cell_first
    
    
    subroutine write_xyz(filename, nat, symbols, pos)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        double precision, intent(in) :: pos(3,nat)
    
        integer :: unit, i
    
        unit = 20
        open(unit=unit, file=trim(filename), status='replace', action='write')
    
        write(unit, '(I0)') nat
        write(unit, '(A)') 'Supercell written from .bands.in'
    
        do i = 1, nat
            write(unit, '(A2,3(1X,F20.10))') trim(symbols(i)), pos(1,i), pos(2,i), pos(3,i)
        end do
    
        close(unit)
    end subroutine write_xyz
    
    ! !   subroutine build_supercell(cell, layers, nat, symbols, pos, nat_sc, symbols_sc, pos_sc)
    ! subroutine build_supercell(filename)
    !     implicit none

    !     character(len=*), intent(in) :: filename

    !     double precision :: cell(3,3)
    !     integer :: layers(3)
    !     integer :: nat
    !     character(len=2), allocatable :: symbols(:)
    !     double precision, allocatable :: pos(:,:)
    
    !     integer :: nat_sc_in,nat_sc_out
    !     character(len=2), allocatable :: symbols_sc_in(:),symbols_sc_out(:)
    !     double precision, allocatable :: pos_sc_in(:,:),pos_sc_out(:,:)

    !     double precision :: delta_shell
    
    !     integer :: n1, n2, n3
    !     integer :: iatom, idx
    !     integer :: ncell
    !     double precision :: shift(3)
    !     character(len=:),allocatable :: outfile


    !     ! ! for Passivation
    !     ! integer :: n_override, n_rules
    !     ! character(len=2), allocatable :: override_symbols(:), host_symbols(:), pass_symbols(:)
    !     ! integer, allocatable :: override_coords(:)
    !     ! double precision, allocatable :: bond_lengths(:)

    !     ! logical, allocatable :: adj_clean(:,:)
    !     ! integer, allocatable :: neighbor_count(:), ideal_coord(:), ndangling(:)
    !     ! character(len=32), allocatable :: env_labels(:)

    !     ! integer :: nat_pass
    !     ! character(len=2), allocatable :: symbols_pass(:)
    !     ! double precision, allocatable :: pos_pass(:,:)
    !     ! double precision :: delta_shell




    !     ! Read the .bands.in file
    !     call read_bands_input(filename, cell, layers, nat, symbols, pos)
    
    !     ncell = (2*layers(1)+1) * (2*layers(2)+1) * (2*layers(3)+1)
    !     nat_sc_in = nat * ncell
    
    !     allocate(symbols_sc_in(nat_sc_in))
    !     allocate(pos_sc_in(3,nat_sc_in))

    !     allocate(symbols_sc_out(nat_sc_in))
    !     allocate(pos_sc_out(3,nat_sc_in))
    
    !     idx = 0
    !     do n1 = -layers(1), layers(1)
    !         do n2 = -layers(2), layers(2)
    !             do n3 = -layers(3), layers(3)

    !                 shift = dble(n1)*cell(:,1) + dble(n2)*cell(:,2) + dble(n3)*cell(:,3)

    !                 do iatom = 1, nat
    !                     idx = idx + 1
    !                     symbols_sc_in(idx) = symbols(iatom)
    !                     pos_sc_in(:,idx) = pos(:,iatom) + shift
    !                 end do

    !             end do
    !         end do
    !     end do

    !     ! Put the original unit-cell atoms at the top of the xyz file
    !     call reorder_original_cell_first(cell, layers, nat, nat_sc_in, symbols_sc_in, pos_sc_in)


    !     ! Filter out all disconnected atoms or fragments from the built supercell
    !     delta_shell = 0.05d0
    !     call cleanup_supercell_by_connectivity(nat, delta_shell, nat_sc_in, symbols_sc_in, pos_sc_in,&
    !                                                              nat_sc_out, symbols_sc_out, pos_sc_out)


    !     ! Write the xyz file
    !     allocate(character(len=100) :: outfile)
    !     outfile=trim(filename)//'_cluster.xyz'
    !     call write_xyz(outfile, nat_sc_out, symbols_sc_out, pos_sc_out)

    
    ! end subroutine build_supercell


    subroutine build_supercell_x(cell, layers, nat, symbols, pos, nat_sc, symbols_sc, pos_sc)
        implicit none
        double precision, intent(in) :: cell(3,3)
        integer, intent(in) :: layers(3)
        integer, intent(in) :: nat
        character(len=*), intent(in) :: symbols(nat)
        double precision, intent(in) :: pos(3,nat)
    
        integer, intent(out) :: nat_sc
        character(len=2), allocatable, intent(out) :: symbols_sc(:)
        double precision, allocatable, intent(out) :: pos_sc(:,:)
    
        integer :: n1, n2, n3
        integer :: iatom, idx
        integer :: ncell
        double precision :: shift(3)

        ! allocate(symbols(nat))
        ! allocate(pos(3,nat))
    
        ncell = (2*layers(1)+1) * (2*layers(2)+1) * (2*layers(3)+1)
        nat_sc = nat * ncell
    
        allocate(symbols_sc(nat_sc))
        allocate(pos_sc(3,nat_sc))
    
        idx = 0
        do n1 = -layers(1), layers(1)
          do n2 = -layers(2), layers(2)
            do n3 = -layers(3), layers(3)
    
              shift = dble(n1)*cell(:,1) + dble(n2)*cell(:,2) + dble(n3)*cell(:,3)
    
              do iatom = 1, nat
                idx = idx + 1
                symbols_sc(idx) = symbols(iatom)
                pos_sc(:,idx) = pos(:,iatom) + shift
              end do
    
            end do
          end do
        end do
    
    end subroutine build_supercell_x



















    subroutine build_adjacency_from_distance_shells(nat, pos, delta_shell, adj)
        implicit none
        integer, intent(in) :: nat
        double precision, intent(in) :: pos(3,nat)
        double precision, intent(in) :: delta_shell
        logical, allocatable, intent(out) :: adj(:,:)
      
        integer :: i, j
        double precision, allocatable :: dist(:)
        double precision :: dx, dy, dz, dij, dmin, cutoff
        logical, allocatable :: shell_raw(:,:)
      
        allocate(adj(nat,nat))
        allocate(shell_raw(nat,nat))
        allocate(dist(nat))
      
        adj = .false.
        shell_raw = .false.
      
        do i = 1, nat
      
            dist = huge(1.0d0)
        
            do j = 1, nat
                if (j /= i) then
                dx = pos(1,j) - pos(1,i)
                dy = pos(2,j) - pos(2,i)
                dz = pos(3,j) - pos(3,i)
                dij = sqrt(dx*dx + dy*dy + dz*dz)
                dist(j) = dij
                end if
            end do
        
            dmin = minval(dist)
        
            if (dmin >= huge(1.0d0)/10.0d0) then
                cycle
            end if
        
            cutoff = (1.0d0 + delta_shell) * dmin
        
            do j = 1, nat
                if (j /= i) then
                if (dist(j) <= cutoff) then
                    shell_raw(i,j) = .true.
                end if
                end if
            end do
      
        end do
      
        ! Symmetrize:
        ! connect i-j if j is in i's shell OR i is in j's shell
        do i = 1, nat
            do j = 1, nat
                ! if (i /= j) then
                !   adj(i,j) = shell_raw(i,j) .or. shell_raw(j,i)
                ! end if

                if (i /= j) then
                    adj(i,j) = shell_raw(i,j) .and. shell_raw(j,i)
                else
                    adj(i,j) = .false.
                end if

            end do
        end do
      
        deallocate(shell_raw)
        deallocate(dist)
      
    end subroutine build_adjacency_from_distance_shells

    subroutine bfs_connected_component(nat, adj, seed, visited)
        implicit none
        integer, intent(in) :: nat
        logical, intent(in) :: adj(nat,nat)
        integer, intent(in) :: seed
        logical, intent(out) :: visited(nat)
      
        integer :: queue(nat)
        integer :: head, tail
        integer :: i, j
      
        visited = .false.
      
        if (seed < 1 .or. seed > nat) then
            print *, 'Error in bfs_connected_component: invalid seed = ', seed
            stop
        end if
      
        head = 1
        tail = 1
        queue(1) = seed
        visited(seed) = .true.
      
        do while (head <= tail)
            i = queue(head)
            head = head + 1
        
            do j = 1, nat
                if (adj(i,j) .and. (.not. visited(j))) then
                    tail = tail + 1
                    queue(tail) = j
                    visited(j) = .true.
                end if
            end do
        end do
      
    end subroutine bfs_connected_component

    subroutine find_seed_from_central_cell(nat_unit, nat_sc, adj, seed)
        implicit none
        integer, intent(in) :: nat_unit
        integer, intent(in) :: nat_sc
        logical, intent(in) :: adj(nat_sc,nat_sc)
        integer, intent(out) :: seed
      
        integer :: i, degree, best_degree
      
        ! Since reorder_original_cell_first was already called,
        ! atoms 1:nat_unit are the original central-cell atoms.
        ! Pick the one with the largest graph degree as seed.
        ! This is more robust than always choosing atom 1.
      
        seed = 1
        best_degree = -1
      
        do i = 1, nat_unit
            degree = count(adj(i,:))
            if (degree > best_degree) then
                best_degree = degree
                seed = i
            end if
        end do
      
    end subroutine find_seed_from_central_cell

    subroutine remove_disconnected_fragments(nat_in, symbols_in, pos_in, visited, nat_out, symbols_out, pos_out)
        implicit none
        integer, intent(in) :: nat_in
        character(len=2), intent(in) :: symbols_in(nat_in)
        double precision, intent(in) :: pos_in(3,nat_in)
        logical, intent(in) :: visited(nat_in)

        integer, intent(out) :: nat_out
        character(len=2), allocatable, intent(out) :: symbols_out(:)
        double precision, allocatable, intent(out) :: pos_out(:,:)

        integer :: i, idx

        nat_out = count(visited)

        allocate(symbols_out(nat_out))
        allocate(pos_out(3,nat_out))

        idx = 0
        do i = 1, nat_in
            if (visited(i)) then
                idx = idx + 1
                symbols_out(idx) = symbols_in(i)
                pos_out(:,idx) = pos_in(:,i)
            end if
        end do

    end subroutine remove_disconnected_fragments

    ! subroutine cleanup_supercell_by_connectivity(nat_unit, delta_shell, nat_sc_in, symbols_sc_in, pos_sc_in, nat_sc_out, symbols_sc_out, pos_sc_out)
    !     implicit none
    !     integer, intent(in) :: nat_unit
    !     integer, intent(in) :: nat_sc_in
    !     character(len=2), intent(in) :: symbols_sc_in(nat_sc_in)
    !     double precision, intent(in) :: pos_sc_in(3,nat_sc_in)
    !     double precision, intent(in) :: delta_shell

    !     integer, intent(out) :: nat_sc_out
    !     character(len=2), allocatable, intent(out) :: symbols_sc_out(:)
    !     double precision, allocatable, intent(out) :: pos_sc_out(:,:)

    !     logical, allocatable :: adj(:,:)
    !     logical :: visited(nat_sc_in)
    !     integer :: seed,i

    !     call build_adjacency_from_distance_shells(nat_sc_in, pos_sc_in, delta_shell, adj)

    !     call find_seed_from_central_cell(nat_unit, nat_sc_in, adj, seed)

    !     call bfs_connected_component(nat_sc_in, adj, seed, visited)

    !     call remove_disconnected_fragments(nat_sc_in, symbols_sc_in, pos_sc_in, visited, &
    !     nat_sc_out, symbols_sc_out, pos_sc_out)

    !     deallocate(adj)

    ! end subroutine cleanup_supercell_by_connectivity


    subroutine cleanup_supercell_by_connectivity(nat_unit, delta_shell, nat_sc_in, symbols_sc_in, pos_sc_in, layers, &
        nat_sc_out, symbols_sc_out, pos_sc_out)
        implicit none
        integer, intent(in) :: nat_unit
        integer, intent(in) :: nat_sc_in
        character(len=2), intent(in) :: symbols_sc_in(nat_sc_in)
        double precision, intent(in) :: pos_sc_in(3,nat_sc_in)
        integer, intent(in) :: layers(3)
        double precision, intent(in) :: delta_shell

        integer, intent(out) :: nat_sc_out
        character(len=2), allocatable, intent(out) :: symbols_sc_out(:)
        double precision, allocatable, intent(out) :: pos_sc_out(:,:)

        logical, allocatable :: adj(:,:)
        logical :: visited(nat_sc_in)
        logical :: changed
        integer :: seed
        integer :: ndim
        integer :: i, j
        integer :: deg_vis

        ! -------------------------------------------------
        ! 1. Build adjacency graph from geometry
        ! -------------------------------------------------
        call build_adjacency_from_distance_shells(nat_sc_in, pos_sc_in, delta_shell, adj)

        ! -------------------------------------------------
        ! 2. Choose seed from central unit cell
        ! -------------------------------------------------
        call find_seed_from_central_cell(nat_unit, nat_sc_in, adj, seed)

        ! -------------------------------------------------
        ! 3. Keep only the connected component containing the seed
        ! -------------------------------------------------
        call bfs_connected_component(nat_sc_in, adj, seed, visited)

        ! -------------------------------------------------
        ! 4. Detect periodic dimension from layers
        ! -------------------------------------------------
        call get_periodic_dimension(layers, ndim)

        ! -------------------------------------------------
        ! 5. Special pruning for 2D periodic structures:
        !    iteratively remove visited atoms with fewer than
        !    2 visited neighbors
        ! -------------------------------------------------
        if (ndim == 2) then
        changed = .true.

        do while (changed)
        changed = .false.

        do i = 1, nat_sc_in
        if (visited(i)) then
        deg_vis = 0
        do j = 1, nat_sc_in
        if (visited(j) .and. adj(i,j)) then
        deg_vis = deg_vis + 1
        end if
        end do

        if (deg_vis < 2) then
        visited(i) = .false.
        changed = .true.
        end if
        end if
        end do

        end do
        end if

        ! -------------------------------------------------
        ! 6. Remove all atoms not marked visited
        ! -------------------------------------------------
        call remove_disconnected_fragments(nat_sc_in, symbols_sc_in, pos_sc_in, visited, &
        nat_sc_out, symbols_sc_out, pos_sc_out)

        deallocate(adj)

    end subroutine cleanup_supercell_by_connectivity






    ! Passivation

    subroutine get_periodic_dimension(layers, ndim)
        implicit none
        integer, intent(in)  :: layers(3)
        integer, intent(out) :: ndim
      
        ndim = 0
        if (layers(1) > 0) ndim = ndim + 1
        if (layers(2) > 0) ndim = ndim + 1
        if (layers(3) > 0) ndim = ndim + 1
      
    end subroutine get_periodic_dimension

    subroutine get_ideal_coordination(symbol, layers, ideal_coord, env_label)
        implicit none
        character(len=*), intent(in)  :: symbol
        integer, intent(in)           :: layers(3)
        integer, intent(out)          :: ideal_coord
        character(len=*), intent(out) :: env_label
      
        integer :: ndim
        character(len=16) :: sym
      
        call get_periodic_dimension(layers, ndim)
      
        sym = adjustl(symbol)
      
        select case (trim(sym))
      
        ! -------------------------
        ! Group IV / tetrahedral semiconductors
        ! -------------------------
        case ('Si')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('Ge')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('Ga')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('As')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('Al')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('P')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('In')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        case ('N')
          ideal_coord = 4
          env_label   = 'tetrahedral'
      
        ! -------------------------
        ! Carbon: dimension-dependent default
        ! -------------------------
        case ('C')
          select case (ndim)
          case (3)
            ideal_coord = 4
            env_label   = 'C_sp3'
          case (2)
            ideal_coord = 3
            env_label   = 'C_sp2'
          case (1)
            ideal_coord = 2
            env_label   = 'C_sp'
          case default
            ideal_coord = 4
            env_label   = 'C_default'
          end select
      
        ! -------------------------
        ! Chalcogens / common divalent passivation-like atoms
        ! -------------------------
        case ('O')
          ideal_coord = 2
          env_label   = 'divalent'
      
        case ('S')
          ideal_coord = 2
          env_label   = 'divalent'
      
        case ('Se')
          ideal_coord = 2
          env_label   = 'divalent'
      
        ! -------------------------
        ! Monovalent passivants
        ! -------------------------
        case ('H')
          ideal_coord = 1
          env_label   = 'monovalent'
      
        case ('F')
          ideal_coord = 1
          env_label   = 'monovalent'
      
        case ('Cl')
          ideal_coord = 1
          env_label   = 'monovalent'
      
        case ('Br')
          ideal_coord = 1
          env_label   = 'monovalent'
      
        ! -------------------------
        ! Boron
        ! -------------------------
        case ('B')
          if (ndim == 3) then
            ideal_coord = 4
            env_label   = 'B_sp3_like'
          else
            ideal_coord = 3
            env_label   = 'B_sp2_like'
          end if
      
        ! -------------------------
        ! Fallback
        ! -------------------------
        case default
          ideal_coord = -1
          env_label   = 'unknown'
      
        end select
      
    end subroutine get_ideal_coordination

    subroutine print_atom_coordination_table(nat, symbols, layers)
        implicit none
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        integer, intent(in) :: layers(3)
      
        integer :: i, coord
        character(len=32) :: env
      
        print *, '-----------------------------------------------'
        print *, 'Atom   Symbol   IdealCoord   Environment'
        print *, '-----------------------------------------------'
      
        do i = 1, nat
          call get_ideal_coordination(symbols(i), layers, coord, env)
          write(*,'(I5,3X,A2,7X,I3,8X,A)') i, trim(symbols(i)), coord, trim(env)
        end do
      
        print *, '-----------------------------------------------'
      
    end subroutine print_atom_coordination_table


    subroutine read_ideal_coordination_overrides(filename, n_override, override_symbols, override_coords)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(out) :: n_override
        character(len=2), allocatable, intent(out) :: override_symbols(:)
        integer, allocatable, intent(out) :: override_coords(:)
      
        integer :: unit, ios, count_lines, i
        character(len=256) :: line
        character(len=2) :: sym
        integer :: coord
        logical :: in_section
      
        n_override = 0
        count_lines = 0
        in_section = .false.
      
        unit = 30
        open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
        if (ios /= 0) then
          print *, 'Error: cannot open input file in read_ideal_coordination_overrides.'
          stop
        end if
      
        ! -----------------------------
        ! First pass: count entries
        ! -----------------------------
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
      
          line = adjustl(line)
          if (len_trim(line) == 0) cycle
      
          if (index(line, 'IDEAL_COORDINATION') == 1) then
            in_section = .true.
            cycle
          end if
      
          if (in_section) then
            ! Stop when a new section begins
            if (index(line, 'CELL_PARAMETERS') == 1 .or. &
                index(line, 'SUPERCELL_LAYERS') == 1 .or. &
                index(line, 'ATOMIC_POSITIONS') == 1) exit
      
            read(line, *, iostat=ios) sym, coord
            if (ios == 0) then
              count_lines = count_lines + 1
            end if
          end if
        end do
      
        close(unit)
      
        n_override = count_lines
      
        if (n_override <= 0) then
          allocate(override_symbols(0))
          allocate(override_coords(0))
          return
        end if
      
        allocate(override_symbols(n_override))
        allocate(override_coords(n_override))
      
        ! -----------------------------
        ! Second pass: read entries
        ! -----------------------------
        open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
        if (ios /= 0) then
          print *, 'Error: cannot reopen input file in read_ideal_coordination_overrides.'
          stop
        end if
      
        in_section = .false.
        i = 0
      
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
      
          line = adjustl(line)
          if (len_trim(line) == 0) cycle
      
          if (index(line, 'IDEAL_COORDINATION') == 1) then
            in_section = .true.
            cycle
          end if
      
          if (in_section) then
            if (index(line, 'CELL_PARAMETERS') == 1 .or. &
                index(line, 'SUPERCELL_LAYERS') == 1 .or. &
                index(line, 'ATOMIC_POSITIONS') == 1) exit
      
            read(line, *, iostat=ios) sym, coord
            if (ios == 0) then
              i = i + 1
              override_symbols(i) = sym
              override_coords(i) = coord
            end if
          end if
        end do
      
        close(unit)
      
    end subroutine read_ideal_coordination_overrides


    subroutine get_ideal_coordination_with_override(symbol, layers, &
        n_override, override_symbols, override_coords, &
        ideal_coord, env_label)
        implicit none
        character(len=*), intent(in) :: symbol
        integer, intent(in) :: layers(3)
        integer, intent(in) :: n_override
        character(len=2), intent(in) :: override_symbols(:)
        integer, intent(in) :: override_coords(:)

        integer, intent(out) :: ideal_coord
        character(len=*), intent(out) :: env_label

        integer :: i
        logical :: found

        found = .false.

        do i = 1, n_override
        if (trim(adjustl(symbol)) == trim(adjustl(override_symbols(i)))) then
        ideal_coord = override_coords(i)
        env_label = 'user_override'
        found = .true.
        exit
        end if
        end do

        if (.not. found) then
        call get_ideal_coordination(symbol, layers, ideal_coord, env_label)
        end if

    end subroutine get_ideal_coordination_with_override


    subroutine print_ideal_coordination_overrides(n_override, override_symbols, override_coords)
        implicit none
        integer, intent(in) :: n_override
        character(len=2), intent(in) :: override_symbols(:)
        integer, intent(in) :: override_coords(:)
      
        integer :: i
      
        print *, '----------------------------------'
        print *, 'IDEAL_COORDINATION overrides'
        print *, '----------------------------------'
      
        if (n_override == 0) then
          print *, 'No user overrides found.'
        else
          do i = 1, n_override
            write(*,'(A2,3X,I3)') trim(override_symbols(i)), override_coords(i)
          end do
        end if
      
        print *, '----------------------------------'
      
    end subroutine print_ideal_coordination_overrides




    subroutine read_passivation_rules(filename, n_rules, host_symbols, pass_symbols, bond_lengths)
        implicit none
        character(len=*), intent(in) :: filename
        integer, intent(out) :: n_rules
        character(len=2), allocatable, intent(out) :: host_symbols(:)
        character(len=2), allocatable, intent(out) :: pass_symbols(:)
        double precision, allocatable, intent(out) :: bond_lengths(:)
      
        integer :: unit, ios, count_lines, i
        character(len=256) :: line
        character(len=2) :: host_sym, pass_sym
        double precision :: blen
        logical :: in_section
      
        n_rules = 0
        count_lines = 0
        in_section = .false.
      
        unit = 40
        open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
        if (ios /= 0) then
          print *, 'Error: cannot open input file in read_passivation_rules.'
          stop
        end if
      
        ! First pass: count lines
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
      
          line = adjustl(line)
          if (len_trim(line) == 0) cycle
      
          if (index(line, 'PASSIVATION_RULES') == 1) then
            in_section = .true.
            cycle
          end if
      
          if (in_section) then
            if (index(line, 'CELL_PARAMETERS') == 1 .or. &
                index(line, 'SUPERCELL_LAYERS') == 1 .or. &
                index(line, 'IDEAL_COORDINATION') == 1 .or. &
                index(line, 'ATOMIC_POSITIONS') == 1) exit
      
            read(line, *, iostat=ios) host_sym, pass_sym, blen
            if (ios == 0) count_lines = count_lines + 1
          end if
        end do
      
        close(unit)
      
        n_rules = count_lines
      
        if (n_rules <= 0) then
          allocate(host_symbols(0))
          allocate(pass_symbols(0))
          allocate(bond_lengths(0))
          return
        end if
      
        allocate(host_symbols(n_rules))
        allocate(pass_symbols(n_rules))
        allocate(bond_lengths(n_rules))
      
        ! Second pass: read entries
        open(unit=unit, file=trim(filename)//'.bands.in', status='old', action='read', iostat=ios)
        if (ios /= 0) then
          print *, 'Error: cannot reopen input file in read_passivation_rules.'
          stop
        end if
      
        in_section = .false.
        i = 0
      
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
      
          line = adjustl(line)
          if (len_trim(line) == 0) cycle
      
          if (index(line, 'PASSIVATION_RULES') == 1) then
            in_section = .true.
            cycle
          end if
      
          if (in_section) then
            if (index(line, 'CELL_PARAMETERS') == 1 .or. &
                index(line, 'SUPERCELL_LAYERS') == 1 .or. &
                index(line, 'IDEAL_COORDINATION') == 1 .or. &
                index(line, 'ATOMIC_POSITIONS') == 1) exit
      
            read(line, *, iostat=ios) host_sym, pass_sym, blen
            if (ios == 0) then
              i = i + 1
              host_symbols(i) = host_sym
              pass_symbols(i) = pass_sym
              bond_lengths(i) = blen
            end if
          end if
        end do
      
        close(unit)
      
    end subroutine read_passivation_rules


    subroutine get_passivation_rule(symbol, n_rules, host_symbols, pass_symbols, bond_lengths, &
        found_rule, pass_symbol, bond_length)
        implicit none
        character(len=*), intent(in) :: symbol
        integer, intent(in) :: n_rules
        character(len=2), intent(in) :: host_symbols(:)
        character(len=2), intent(in) :: pass_symbols(:)
        double precision, intent(in) :: bond_lengths(:)

        logical, intent(out) :: found_rule
        character(len=2), intent(out) :: pass_symbol
        double precision, intent(out) :: bond_length

        integer :: i

        found_rule = .false.
        pass_symbol = '  '
        bond_length = -1.0d0

        do i = 1, n_rules
        if (trim(adjustl(symbol)) == trim(adjustl(host_symbols(i)))) then
        found_rule = .true.
        pass_symbol = pass_symbols(i)
        bond_length = bond_lengths(i)
        exit
        end if
        end do

    end subroutine get_passivation_rule

    subroutine count_bonded_neighbors_from_adjacency(nat, adj, neighbor_count)
        implicit none
        integer, intent(in) :: nat
        logical, intent(in) :: adj(nat,nat)
        integer, intent(out) :: neighbor_count(nat)
      
        integer :: i
      
        do i = 1, nat
          neighbor_count(i) = count(adj(i,:))
        end do
      
    end subroutine count_bonded_neighbors_from_adjacency

    subroutine analyze_dangling_bonds(nat, symbols, layers, adj, &
        n_override, override_symbols, override_coords, &
        neighbor_count, ideal_coord, ndangling, env_labels)
        implicit none
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        integer, intent(in) :: layers(3)
        logical, intent(in) :: adj(nat,nat)

        integer, intent(in) :: n_override
        character(len=2), intent(in) :: override_symbols(:)
        integer, intent(in) :: override_coords(:)

        integer, intent(out) :: neighbor_count(nat)
        integer, intent(out) :: ideal_coord(nat)
        integer, intent(out) :: ndangling(nat)
        character(len=32), intent(out) :: env_labels(nat)

        integer :: i

        call count_bonded_neighbors_from_adjacency(nat, adj, neighbor_count)

        do i = 1, nat
        call get_ideal_coordination_with_override(symbols(i), layers, &
                            n_override, override_symbols, override_coords, &
                            ideal_coord(i), env_labels(i))

        if (ideal_coord(i) < 0) then
        ndangling(i) = 0
        else
        ndangling(i) = max(0, ideal_coord(i) - neighbor_count(i))
        end if
        end do

    end subroutine analyze_dangling_bonds


    ! subroutine infer_single_dangling_direction(iatom, nat, pos, adj, direction, ok)
    !     implicit none
    !     integer, intent(in) :: iatom, nat
    !     double precision, intent(in) :: pos(3,nat)
    !     logical, intent(in) :: adj(nat,nat)
      
    !     double precision, intent(out) :: direction(3)
    !     logical, intent(out) :: ok
      
    !     integer :: j
    !     double precision :: vec(3), normv
    !     double precision :: sumvec(3)
      
    !     sumvec = 0.0d0
    !     ok = .false.
      
    !     do j = 1, nat
    !       if (adj(iatom,j)) then
    !         vec = pos(:,j) - pos(:,iatom)
    !         normv = sqrt(dot_product(vec, vec))
    !         if (normv > 1.0d-12) then
    !           sumvec = sumvec + vec / normv
    !         end if
    !       end if
    !     end do
      
    !     normv = sqrt(dot_product(sumvec, sumvec))
    !     if (normv > 1.0d-12) then
    !       direction = -sumvec / normv
    !       ok = .true.
    !     else
    !       direction = 0.0d0
    !       ok = .false.
    !     end if
      
    ! end subroutine infer_single_dangling_direction


    ! subroutine infer_missing_directions(iatom, nat, pos, adj, nmissing, directions, ok)
    !     implicit none
    !     integer, intent(in) :: iatom, nat
    !     double precision, intent(in) :: pos(3,nat)
    !     logical, intent(in) :: adj(nat,nat)
    !     integer, intent(in) :: nmissing
      
    !     double precision, intent(out) :: directions(3,3)
    !     logical, intent(out) :: ok
      
    !     integer :: j, m
    !     double precision :: vec(3), normv
    !     double precision :: sumvec(3), axis(3)
    !     double precision :: e1(3), e2(3), erand(3)
    !     double precision :: phi0, phi, rnd
    !     double precision :: acoef, bcoef
    !     logical :: ok1, ok2
    !     double precision, parameter :: pi = 3.14159265358979323846d0
      
    !     directions = 0.0d0
    !     ok = .false.
      
    !     if (nmissing < 1 .or. nmissing > 3) return
      
    !     ! Sum unit vectors toward existing bonded neighbors
    !     sumvec = 0.0d0
    !     do j = 1, nat
    !       if (adj(iatom,j)) then
    !         vec = pos(:,j) - pos(:,iatom)
    !         normv = sqrt(dot_product(vec, vec))
    !         if (normv > 1.0d-12) then
    !           sumvec = sumvec + vec / normv
    !         end if
    !       end if
    !     end do
      
    !     axis = -sumvec
    !     call normalize_vector(axis, ok1)
    !     if (.not. ok1) then
    !       ! Fallback if sumvec is too small
    !       axis = (/ 0.0d0, 0.0d0, 1.0d0 /)
    !       call normalize_vector(axis, ok1)
    !       if (.not. ok1) return
    !     end if
      
    !     if (nmissing == 1) then
    !       directions(:,1) = axis
    !       ok = .true.
    !       return
    !     end if
      
    !     call build_perpendicular_basis(axis, e1, e2, ok2)
    !     if (.not. ok2) return
      
    !     call random_number(rnd)
    !     phi0 = 2.0d0 * pi * rnd
      
    !     select case (nmissing)
      
    !     case (2)
    !       ! Tetrahedral-like two missing bonds around axis
    !       acoef = 1.0d0 / sqrt(3.0d0)
    !       bcoef = sqrt(2.0d0 / 3.0d0)
      
    !       erand = cos(phi0)*e1 + sin(phi0)*e2
      
    !       directions(:,1) = acoef*axis + bcoef*erand
    !       directions(:,2) = acoef*axis - bcoef*erand
      
    !       call normalize_vector(directions(:,1), ok1)
    !       if (.not. ok1) return
    !       call normalize_vector(directions(:,2), ok1)
    !       if (.not. ok1) return
      
    !       ok = .true.
      
    !     case (3)
    !       ! Three tetrahedral-like missing bonds around axis
    !       acoef = 1.0d0 / 3.0d0
    !       bcoef = 2.0d0 * sqrt(2.0d0) / 3.0d0
      
    !       do m = 1, 3
    !         phi = phi0 + 2.0d0*pi*dble(m-1)/3.0d0
    !         erand = cos(phi)*e1 + sin(phi)*e2
    !         directions(:,m) = acoef*axis + bcoef*erand
    !         call normalize_vector(directions(:,m), ok1)
    !         if (.not. ok1) return
    !       end do
      
    !       ok = .true.
      
    !     end select
      
    ! end subroutine infer_missing_directions



    subroutine infer_missing_directions(iatom, nat, pos, adj, nmissing, directions, ok)
        implicit none
        integer, intent(in) :: iatom, nat
        double precision, intent(in) :: pos(3,nat)
        logical, intent(in) :: adj(nat,nat)
        integer, intent(in) :: nmissing
      
        double precision, intent(out) :: directions(3,3)
        logical, intent(out) :: ok
      
        integer :: j, m, nnei
        integer :: neigh_list(nat)
        double precision :: vec(3), normv
        double precision :: sumvec(3), axis(3)
        double precision :: e1(3), e2(3), erand(3)
        double precision :: u1(3), u2(3), nplane(3), caxis(3)
        double precision :: phi0, phi, rnd
        double precision :: acoef, bcoef
        logical :: ok1, ok2
        double precision, parameter :: pi = 3.14159265358979323846d0
      
        directions = 0.0d0
        ok = .false.
      
        if (nmissing < 1 .or. nmissing > 3) return
      
        ! Collect bonded neighbors and sum unit vectors
        sumvec = 0.0d0
        nnei = 0
      
        do j = 1, nat
          if (adj(iatom,j)) then
            nnei = nnei + 1
            neigh_list(nnei) = j
      
            vec = pos(:,j) - pos(:,iatom)
            normv = sqrt(dot_product(vec, vec))
            if (normv > 1.0d-12) then
              sumvec = sumvec + vec / normv
            end if
          end if
        end do
      
        axis = -sumvec
        call normalize_vector(axis, ok1)
        if (.not. ok1) then
          axis = (/ 0.0d0, 0.0d0, 1.0d0 /)
          call normalize_vector(axis, ok1)
          if (.not. ok1) return
        end if
      
        ! --------------------------------------------------
        ! 1 missing bond: unchanged
        ! --------------------------------------------------
        if (nmissing == 1) then
          directions(:,1) = axis
          ok = .true.
          return
        end if
      
        ! --------------------------------------------------
        ! 2 missing bonds: rewritten
        ! --------------------------------------------------
        if (nmissing == 2) then
      
          ! Prefer the perpendicular-plane construction when there are exactly
          ! two existing bonded neighbors.
          if (nnei == 2) then
      
            vec = pos(:,neigh_list(1)) - pos(:,iatom)
            normv = sqrt(dot_product(vec, vec))
            if (normv <= 1.0d-12) return
            u1 = vec / normv
      
            vec = pos(:,neigh_list(2)) - pos(:,iatom)
            normv = sqrt(dot_product(vec, vec))
            if (normv <= 1.0d-12) return
            u2 = vec / normv
      
            ! caxis = opposite of existing-bond bisector
            caxis = -(u1 + u2)
            call normalize_vector(caxis, ok1)
            if (.not. ok1) then
              ! fallback to old-style axis
              caxis = axis
              call normalize_vector(caxis, ok1)
              if (.not. ok1) return
            end if
      
            ! normal to plane of existing two bonds
            call cross_product(u1, u2, nplane)
            call normalize_vector(nplane, ok2)
      
            if (ok2) then
              acoef = 1.0d0 / sqrt(3.0d0)
              bcoef = sqrt(2.0d0 / 3.0d0)
      
              directions(:,1) = acoef*caxis + bcoef*nplane
              directions(:,2) = acoef*caxis - bcoef*nplane
      
              call normalize_vector(directions(:,1), ok1)
              if (.not. ok1) return
              call normalize_vector(directions(:,2), ok1)
              if (.not. ok1) return
      
              ok = .true.
              return
            end if
      
            ! If the two existing bonds are nearly collinear, nplane is ill-defined.
            ! Fall through to the generic fallback below.
          end if
      
          ! Generic fallback (same spirit as previous version)
          call build_perpendicular_basis(axis, e1, e2, ok2)
          if (.not. ok2) return
      
          call random_number(rnd)
          phi0 = 2.0d0 * pi * rnd
      
          acoef = 1.0d0 / sqrt(3.0d0)
          bcoef = sqrt(2.0d0 / 3.0d0)
      
          erand = cos(phi0)*e1 + sin(phi0)*e2
      
          directions(:,1) = acoef*axis + bcoef*erand
          directions(:,2) = acoef*axis - bcoef*erand
      
          call normalize_vector(directions(:,1), ok1)
          if (.not. ok1) return
          call normalize_vector(directions(:,2), ok1)
          if (.not. ok1) return
      
          ok = .true.
          return
        end if
      
        ! --------------------------------------------------
        ! 3 missing bonds: unchanged
        ! --------------------------------------------------
        call build_perpendicular_basis(axis, e1, e2, ok2)
        if (.not. ok2) return
      
        call random_number(rnd)
        phi0 = 2.0d0 * pi * rnd
      
        acoef = 1.0d0 / 3.0d0
        bcoef = 2.0d0 * sqrt(2.0d0) / 3.0d0
      
        do m = 1, 3
          phi = phi0 + 2.0d0*pi*dble(m-1)/3.0d0
          erand = cos(phi)*e1 + sin(phi)*e2
          directions(:,m) = acoef*axis + bcoef*erand
          call normalize_vector(directions(:,m), ok1)
          if (.not. ok1) return
        end do
      
        ok = .true.
      
    end subroutine infer_missing_directions

    subroutine count_passivants_to_add(nat, symbols, ndangling, &
        n_rules, host_symbols, pass_symbols, bond_lengths, &
        n_pass_add)
        implicit none
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        integer, intent(in) :: ndangling(nat)

        integer, intent(in) :: n_rules
        character(len=2), intent(in) :: host_symbols(:)
        character(len=2), intent(in) :: pass_symbols(:)
        double precision, intent(in) :: bond_lengths(:)

        integer, intent(out) :: n_pass_add

        integer :: i
        logical :: found_rule
        character(len=2) :: pass_symbol
        double precision :: bond_length

        n_pass_add = 0

        do i = 1, nat
        if (ndangling(i) >= 1 .and. ndangling(i) <= 3) then
        call get_passivation_rule(symbols(i), n_rules, host_symbols, pass_symbols, bond_lengths, &
            found_rule, pass_symbol, bond_length)
        if (found_rule) then
        n_pass_add = n_pass_add + ndangling(i)
        end if
        end if
        end do

    end subroutine count_passivants_to_add

    subroutine add_monovalent_passivation(nat, symbols, pos, adj, ndangling, &
        n_rules, host_symbols, pass_symbols, bond_lengths, &
        nat_out, symbols_out, pos_out)
        implicit none
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        double precision, intent(in) :: pos(3,nat)
        logical, intent(in) :: adj(nat,nat)
        integer, intent(in) :: ndangling(nat)

        integer, intent(in) :: n_rules
        character(len=2), intent(in) :: host_symbols(:)
        character(len=2), intent(in) :: pass_symbols(:)
        double precision, intent(in) :: bond_lengths(:)

        integer, intent(out) :: nat_out
        character(len=2), allocatable, intent(out) :: symbols_out(:)
        double precision, allocatable, intent(out) :: pos_out(:,:)

        integer :: n_pass_add
        integer :: i, k, idx, nmiss
        logical :: found_rule, ok
        character(len=2) :: pass_symbol
        double precision :: bond_length
        double precision :: directions(3,3)

        call count_passivants_to_add(nat, symbols, ndangling, &
        n_rules, host_symbols, pass_symbols, bond_lengths, &
        n_pass_add)

        nat_out = nat + n_pass_add
        allocate(symbols_out(nat_out))
        allocate(pos_out(3,nat_out))

        ! Copy original atoms first
        do i = 1, nat
        symbols_out(i) = symbols(i)
        pos_out(:,i) = pos(:,i)
        end do

        idx = nat

        do i = 1, nat

        nmiss = ndangling(i)

        if (nmiss >= 1 .and. nmiss <= 3) then

        call get_passivation_rule(symbols(i), n_rules, host_symbols, pass_symbols, bond_lengths, &
        found_rule, pass_symbol, bond_length)

        if (found_rule) then

        call infer_missing_directions(i, nat, pos, adj, nmiss, directions, ok)

        if (ok) then
        do k = 1, nmiss
        idx = idx + 1
        symbols_out(idx) = pass_symbol
        pos_out(:,idx) = pos(:,i) + bond_length * directions(:,k)
        end do
        else
        print *, 'Warning: could not infer missing directions for atom ', i, &
        ' with ', nmiss, ' dangling bonds.'
        end if

        end if

        else if (nmiss > 3) then
        print *, 'Warning: atom ', i, ' has ', nmiss, &
        ' dangling bonds; >3 case not implemented.'
        end if

        end do

        if (idx /= nat_out) then
        call shrink_atom_arrays(idx, symbols_out, pos_out)
        nat_out = idx
        end if

    end subroutine add_monovalent_passivation






    subroutine shrink_atom_arrays(nat_new, symbols, pos)
        implicit none
        integer, intent(in) :: nat_new
        character(len=2), allocatable, intent(inout) :: symbols(:)
        double precision, allocatable, intent(inout) :: pos(:,:)
      
        character(len=2), allocatable :: tmp_symbols(:)
        double precision, allocatable :: tmp_pos(:,:)
      
        allocate(tmp_symbols(nat_new))
        allocate(tmp_pos(3,nat_new))
      
        tmp_symbols = symbols(1:nat_new)
        tmp_pos = pos(:,1:nat_new)
      
        deallocate(symbols)
        deallocate(pos)
      
        allocate(symbols(nat_new))
        allocate(pos(3,nat_new))
      
        symbols = tmp_symbols
        pos = tmp_pos
      
        deallocate(tmp_symbols)
        deallocate(tmp_pos)
      
    end subroutine shrink_atom_arrays

    subroutine print_dangling_bond_report(nat, symbols, neighbor_count, ideal_coord, ndangling, env_labels)
        implicit none
        integer, intent(in) :: nat
        character(len=2), intent(in) :: symbols(nat)
        integer, intent(in) :: neighbor_count(nat)
        integer, intent(in) :: ideal_coord(nat)
        integer, intent(in) :: ndangling(nat)
        character(len=32), intent(in) :: env_labels(nat)
      
        integer :: i
      
        print *, '-----------------------------------------------------------------'
        print *, 'Atom   Sym   Neigh   Ideal   Dangling   Environment'
        print *, '-----------------------------------------------------------------'
      
        do i = 1, nat
          write(*,'(I5,3X,A2,4X,I3,5X,I3,7X,I3,8X,A)') &
               i, trim(symbols(i)), neighbor_count(i), ideal_coord(i), ndangling(i), trim(env_labels(i))
        end do
      
        print *, '-----------------------------------------------------------------'
      
    end subroutine print_dangling_bond_report



    subroutine cross_product(a, b, c)
        implicit none
        double precision, intent(in)  :: a(3), b(3)
        double precision, intent(out) :: c(3)
      
        c(1) = a(2)*b(3) - a(3)*b(2)
        c(2) = a(3)*b(1) - a(1)*b(3)
        c(3) = a(1)*b(2) - a(2)*b(1)
      
    end subroutine cross_product


    subroutine normalize_vector(v, ok)
        implicit none
        double precision, intent(inout) :: v(3)
        logical, intent(out)    :: ok
      
        double precision :: nrm
      
        nrm = sqrt(dot_product(v, v))
        if (nrm > 1.0d-12) then
          v = v / nrm
          ok = .true.
        else
          ok = .false.
        end if
      
    end subroutine normalize_vector


    subroutine build_perpendicular_basis(axis, e1, e2, ok)
        implicit none
        double precision, intent(in)  :: axis(3)
        double precision, intent(out) :: e1(3), e2(3)
        logical, intent(out)  :: ok
      
        double precision :: ref(3)
        logical :: ok1, ok2
      
        ok = .false.
      
        if (abs(axis(1)) < 0.9d0) then
          ref = (/ 1.0d0, 0.0d0, 0.0d0 /)
        else
          ref = (/ 0.0d0, 1.0d0, 0.0d0 /)
        end if
      
        call cross_product(axis, ref, e1)
        call normalize_vector(e1, ok1)
        if (.not. ok1) return
      
        call cross_product(axis, e1, e2)
        call normalize_vector(e2, ok2)
        if (.not. ok2) return
      
        ok = .true.
      
    end subroutine build_perpendicular_basis





    subroutine build_cluster(infile)
        implicit none

        character(len=*), intent(in) :: infile

        character(len=:),allocatable :: outfile

        ! character(len=256) :: infile, outfile

        double precision :: cell(3,3)
        integer :: layers(3),mesh_grid(3)
        integer :: nat, nat_sc, nat_sc_clean
        integer :: n_override, n_rules
        integer :: nat_pass

        character(len=2), allocatable :: symbols(:), symbols_sc(:), symbols_sc_clean(:)
        character(len=2), allocatable :: override_symbols(:)
        character(len=2), allocatable :: host_symbols(:), pass_symbols(:)
        character(len=2), allocatable :: symbols_pass(:)

        logical :: DO_PASSIVATION

        integer, allocatable :: override_coords(:)
        integer, allocatable :: neighbor_count(:), ideal_coord(:), ndangling(:)

        double precision, allocatable :: pos(:,:), pos_sc(:,:), pos_sc_clean(:,:), pos_pass(:,:)
        double precision, allocatable :: bond_lengths(:)

        logical, allocatable :: adj_clean(:,:)

        character(len=32), allocatable :: env_labels(:)

        double precision :: delta_shell


        ! -------------------------------------------------
        ! 1. Read input and build supercell
        ! -------------------------------------------------
        call read_bands_input(infile, cell, layers, mesh_grid, nat, symbols, pos, DO_PASSIVATION=DO_PASSIVATION)

        call build_supercell_x(cell, layers, nat, symbols, pos, nat_sc, symbols_sc, pos_sc)

        call reorder_original_cell_first(cell, layers, nat, nat_sc, symbols_sc, pos_sc)

        ! -------------------------------------------------
        ! 2. Remove disconnected fragments
        ! -------------------------------------------------
        delta_shell = 0.35d0

        ! call cleanup_supercell_by_connectivity(nat, delta_shell, nat_sc, symbols_sc, pos_sc, &
        ! nat_sc_clean, symbols_sc_clean, pos_sc_clean)

        ! add 2D special case to detect atoms with one bonds, and remove the one-bonded atoms from the supercell
        call cleanup_supercell_by_connectivity(nat, delta_shell, nat_sc, symbols_sc, pos_sc, layers, &
        nat_sc_clean, symbols_sc_clean, pos_sc_clean)


        if (DO_PASSIVATION) then
            ! -------------------------------------------------
            ! 3. Read optional coordination override section
            ! -------------------------------------------------
            call read_ideal_coordination_overrides(infile, n_override, override_symbols, override_coords)

            ! Optional
            call print_ideal_coordination_overrides(n_override, override_symbols, override_coords)

            ! -------------------------------------------------
            ! 4. Read passivation rules
            ! -------------------------------------------------
            call read_passivation_rules(infile, n_rules, host_symbols, pass_symbols, bond_lengths)

            ! -------------------------------------------------
            ! 5. Build adjacency graph on cleaned cluster
            ! -------------------------------------------------
            call build_adjacency_from_distance_shells(nat_sc_clean, pos_sc_clean, delta_shell, adj_clean)

            

            ! -------------------------------------------------
            ! 6. Analyze dangling bonds
            ! -------------------------------------------------
            allocate(neighbor_count(nat_sc_clean))
            allocate(ideal_coord(nat_sc_clean))
            allocate(ndangling(nat_sc_clean))
            allocate(env_labels(nat_sc_clean))

            call analyze_dangling_bonds(nat_sc_clean, symbols_sc_clean, layers, adj_clean, &
                                        n_override, override_symbols, override_coords, &
                                        neighbor_count, ideal_coord, ndangling, env_labels)

            ! Optional
            call print_dangling_bond_report(nat_sc_clean, symbols_sc_clean, neighbor_count, &
                                            ideal_coord, ndangling, env_labels)

            ! -------------------------------------------------
            ! 7. Add passivation atoms
            ! -------------------------------------------------
            call add_monovalent_passivation(nat_sc_clean, symbols_sc_clean, pos_sc_clean, adj_clean, ndangling, &
            n_rules, host_symbols, pass_symbols, bond_lengths, &
            nat_pass, symbols_pass, pos_pass)

        else
            ! no passivation: just keep cleaned supercell
            nat_pass = nat_sc_clean
            allocate(symbols_pass(nat_pass))
            allocate(pos_pass(3,nat_pass))
            symbols_pass = symbols_sc_clean
            pos_pass = pos_sc_clean
        end if

        ! -------------------------------------------------
        ! 8. Write final xyz
        ! -------------------------------------------------
        ! call write_xyz(trim(outfile), nat_pass, symbols_pass, pos_pass)

        ! Write the xyz file
        allocate(character(len=100) :: outfile)
        outfile=trim(infile)//'_cluster.xyz'
        call write_xyz(outfile, nat_pass, symbols_pass, pos_pass)

        print *, 'Input file                  : ', trim(infile)//'.bands.in'
        print *, 'Output file                 : ', trim(outfile)
        print *, 'Unit-cell atoms             : ', nat
        print *, 'Supercell atoms before      : ', nat_sc
        print *, 'Supercell atoms after clean : ', nat_sc_clean
        print *, 'Final atoms after passivate : ', nat_pass
        ! print *, 'delta_shell                 : ', delta_shell

    end subroutine build_cluster























    !!!!!!!!! Build unit-cell mesh part 

    subroutine generate_linear_space(xmin, xmax, n, x)
      implicit none
      double precision, intent(in) :: xmin, xmax
      integer, intent(in) :: n
      double precision, intent(out) :: x(n)
    
      integer :: i
    
      if (n == 1) then
        x(1) = xmin
        return
      end if
    
      do i = 1, n
        x(i) = xmin + dble(i-1) * (xmax - xmin) / dble(n-1)
      end do
    
    end subroutine generate_linear_space

    subroutine generate_exp_symmetric_space(n, alpha, x)
      implicit none
      integer, intent(in) :: n
      double precision, intent(in) :: alpha
      double precision, intent(out) :: x(n)
    
      integer :: i, m
      double precision, allocatable :: xpos(:)
      double precision :: s
    
      if (n < 2) then
        print *, 'Error: generate_exp_symmetric_space requires n >= 2'
        stop
      end if
    
      if (mod(n,2) == 1) then
        ! odd number of points: include x=0 exactly
        m = (n + 1) / 2
        allocate(xpos(m))
    
        do i = 1, m
          s = dble(i-1) / dble(m-1)
          xpos(i) = (exp(alpha*s) - 1.0d0) / (exp(alpha) - 1.0d0)
        end do
    
        do i = 1, m-1
          x(i) = -xpos(m-i+1)
        end do
        x(m) = 0.0d0
        do i = m+1, n
          x(i) = xpos(i-m+1)
        end do
    
        deallocate(xpos)
    
      else
        ! even number of points: symmetric, but no exact zero
        m = n / 2
        allocate(xpos(m))
    
        do i = 1, m
          s = dble(i) / dble(m)
          xpos(i) = (exp(alpha*s) - 1.0d0) / (exp(alpha) - 1.0d0)
        end do
    
        do i = 1, m
          x(i) = -xpos(m-i+1)
        end do
        do i = m+1, n
          x(i) = xpos(i-m)
        end do
    
        deallocate(xpos)
      end if
    
    end subroutine generate_exp_symmetric_space


    subroutine write_standard_box_face_nodes(nspacex, nspacey, nspacez, layers)
      implicit none
      integer, intent(in) :: nspacex, nspacey, nspacez
      integer, intent(in) :: layers(3)
    
      integer :: i, j, k, idx
      integer :: nnode
      double precision, allocatable :: linspacex(:), linspacey(:), linspacez(:)
      character(len=256) :: fname
      integer :: unit
      double precision :: alpha
      logical :: x_vac, y_vac, z_vac
    
      if (nspacex < 2 .or. nspacey < 2 .or. nspacez < 2) then
        print *, 'Error: BOUNDARY_MESH_GRID values must each be at least 2.'
        stop
      end if
    
      allocate(linspacex(nspacex))
      allocate(linspacey(nspacey))
      allocate(linspacez(nspacez))
    
      ! -------------------------------------------------
      ! Determine vacuum directions from SUPERCELL_LAYERS
      ! layers(i)=0 => vacuum direction
      ! -------------------------------------------------
      x_vac = (layers(1) == 0)
      y_vac = (layers(2) == 0)
      z_vac = (layers(3) == 0)
    
      ! Exponential strength; you can tune this later
      alpha = 5.0d0
    
      ! -------------------------------------------------
      ! Generate spacing in each coordinate
      ! periodic direction -> linear spacing
      ! vacuum direction   -> exponential spacing
      ! -------------------------------------------------
      if (x_vac) then
        call generate_exp_symmetric_space(nspacex, alpha, linspacex)
      else
        call generate_linear_space(-1.0d0, 1.0d0, nspacex, linspacex)
      end if
    
      if (y_vac) then
        call generate_exp_symmetric_space(nspacey, alpha, linspacey)
      else
        call generate_linear_space(-1.0d0, 1.0d0, nspacey, linspacey)
      end if
    
      if (z_vac) then
        call generate_exp_symmetric_space(nspacez, alpha, linspacez)
      else
        call generate_linear_space(-1.0d0, 1.0d0, nspacez, linspacez)
      end if
    
      ! -------------------------------------------------
      ! face1: (y, z)
      ! -------------------------------------------------
      fname = 'face1.node'
      unit = 101
      open(unit=unit, file=trim(fname), status='replace', action='write')
    
      nnode = nspacey * nspacez
      write(unit,'(I0,1X,I0,1X,I0,1X,I0)') nnode, 2, 0, 1
    
      idx = 0
      do j = 1, nspacey
        do k = 1, nspacez
          idx = idx + 1
          write(unit,'(I8,2(1X,ES24.16))') idx, linspacey(j), linspacez(k)
        end do
      end do
    
      close(unit)
    
      ! -------------------------------------------------
      ! face2: (x, z)
      ! -------------------------------------------------
      fname = 'face2.node'
      unit = 102
      open(unit=unit, file=trim(fname), status='replace', action='write')
    
      nnode = nspacex * nspacez
      write(unit,'(I0,1X,I0,1X,I0,1X,I0)') nnode, 2, 0, 1
    
      idx = 0
      do j = 1, nspacex
        do k = 1, nspacez
          idx = idx + 1
          write(unit,'(I8,2(1X,ES24.16))') idx, linspacex(j), linspacez(k)
        end do
      end do
    
      close(unit)
    
      ! -------------------------------------------------
      ! face3: (x, y)
      ! -------------------------------------------------
      fname = 'face3.node'
      unit = 103
      open(unit=unit, file=trim(fname), status='replace', action='write')
    
      nnode = nspacex * nspacey
      write(unit,'(I0,1X,I0,1X,I0,1X,I0)') nnode, 2, 0, 1
    
      idx = 0
      do j = 1, nspacey
        do k = 1, nspacex
          idx = idx + 1
          write(unit,'(I8,2(1X,ES24.16))') idx, linspacex(k), linspacey(j)
        end do
      end do
    
      close(unit)
    
      deallocate(linspacex)
      deallocate(linspacey)
      deallocate(linspacez)
    
      ! -------------------------------------------------
      ! Run Triangle directly
      ! Requires Fortran 2008 execute_command_line
      ! -------------------------------------------------
      print *, 'Running: triangle -e face1.node'
      call execute_command_line('triangle -e face1.node')
    
      print *, 'Running: triangle -e face2.node'
      call execute_command_line('triangle -e face2.node')
    
      print *, 'Running: triangle -e face3.node'
      call execute_command_line('triangle -e face3.node')
    
    end subroutine write_standard_box_face_nodes


    
    subroutine read_triangle_2d_mesh(base, nnode, xy, ntri, tri)
      implicit none
      character(len=*), intent(in) :: base
      integer, intent(out) :: nnode, ntri
      double precision, allocatable, intent(out) :: xy(:,:)
      integer, allocatable, intent(out) :: tri(:,:)
    
      character(len=256) :: nodefile, elefile
      integer :: unit, ios
      integer :: i, idx
      integer :: dim, nattr, nbmark
      integer :: nnodes_per_tri, tri_attr
      double precision :: x1, x2
    
      nodefile = trim(base)//'.1.node'
      elefile  = trim(base)//'.1.ele'
    
      ! -----------------------------
      ! Read .node
      ! -----------------------------
      unit = 201
      open(unit=unit, file=trim(nodefile), status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot open ', trim(nodefile)
        stop
      end if
    
      read(unit, *, iostat=ios) nnode, dim, nattr, nbmark
      if (ios /= 0) then
        print *, 'Error reading header of ', trim(nodefile)
        stop
      end if
    
      if (dim /= 2) then
        print *, 'Error: expected 2D node file in ', trim(nodefile)
        stop
      end if
    
      allocate(xy(2,nnode))
    
      do i = 1, nnode
        read(unit, *, iostat=ios) idx, x1, x2
        if (ios /= 0) then
          print *, 'Error reading node line in ', trim(nodefile)
          stop
        end if
        xy(1,i) = x1
        xy(2,i) = x2
      end do
    
      close(unit)
    
      ! -----------------------------
      ! Read .ele
      ! -----------------------------
      unit = 202
      open(unit=unit, file=trim(elefile), status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot open ', trim(elefile)
        stop
      end if
    
      read(unit, *, iostat=ios) ntri, nnodes_per_tri, tri_attr
      if (ios /= 0) then
        print *, 'Error reading header of ', trim(elefile)
        stop
      end if
    
      if (nnodes_per_tri /= 3) then
        print *, 'Error: expected triangular elements in ', trim(elefile)
        stop
      end if
    
      allocate(tri(3,ntri))
    
      do i = 1, ntri
        read(unit, *, iostat=ios) idx, tri(1,i), tri(2,i), tri(3,i)
        if (ios /= 0) then
          print *, 'Error reading element line in ', trim(elefile)
          stop
        end if
      end do
    
      close(unit)
    
    end subroutine read_triangle_2d_mesh

    subroutine map_face_node_to_3d(face_id, uv, p3d)
      implicit none
      integer, intent(in) :: face_id
      double precision, intent(in) :: uv(2)
      double precision, intent(out) :: p3d(3)
    
      select case (face_id)
      case (1)
        p3d(1) = -1.0d0
        p3d(2) = uv(1)
        p3d(3) = uv(2)
    
      case (2)
        p3d(1) = uv(1)
        p3d(2) = -1.0d0
        p3d(3) = uv(2)
    
      case (3)
        p3d(1) = uv(1)
        p3d(2) = uv(2)
        p3d(3) = -1.0d0
    
      case (4)
        p3d(1) =  1.0d0
        p3d(2) = uv(1)
        p3d(3) = uv(2)
    
      case (5)
        p3d(1) = uv(1)
        p3d(2) =  1.0d0
        p3d(3) = uv(2)
    
      case (6)
        p3d(1) = uv(1)
        p3d(2) = uv(2)
        p3d(3) =  1.0d0
    
      case default
        print *, 'Error: invalid face_id in map_face_node_to_3d = ', face_id
        stop
      end select
    
    end subroutine map_face_node_to_3d

    subroutine get_face_outward_normal(face_id, normal)
      implicit none
      integer, intent(in) :: face_id
      double precision, intent(out) :: normal(3)
    
      select case (face_id)
      case (1)
        normal = (/ -1.0d0,  0.0d0,  0.0d0 /)
      case (2)
        normal = (/  0.0d0, -1.0d0,  0.0d0 /)
      case (3)
        normal = (/  0.0d0,  0.0d0, -1.0d0 /)
      case (4)
        normal = (/  1.0d0,  0.0d0,  0.0d0 /)
      case (5)
        normal = (/  0.0d0,  1.0d0,  0.0d0 /)
      case (6)
        normal = (/  0.0d0,  0.0d0,  1.0d0 /)
      case default
        print *, 'Error: invalid face_id in get_face_outward_normal = ', face_id
        stop
      end select
    
    end subroutine get_face_outward_normal

    subroutine find_or_add_global_node(p, tol, nnode_box, nodes_box, iglobal)
      implicit none
      double precision, intent(in) :: p(3)
      double precision, intent(in) :: tol
      integer, intent(inout) :: nnode_box
      double precision, intent(inout) :: nodes_box(:,:)
      integer, intent(out) :: iglobal
    
      integer :: i
      double precision :: d2
    
      do i = 1, nnode_box
        d2 = (nodes_box(1,i)-p(1))**2 + (nodes_box(2,i)-p(2))**2 + (nodes_box(3,i)-p(3))**2
        if (d2 <= tol*tol) then
          iglobal = i
          return
        end if
      end do
    
      nnode_box = nnode_box + 1
      nodes_box(:,nnode_box) = p
      iglobal = nnode_box
    
    end subroutine find_or_add_global_node

    subroutine orient_triangle_outward(p1, p2, p3, desired_normal, i1, i2, i3)
      implicit none
      double precision, intent(in) :: p1(3), p2(3), p3(3)
      double precision, intent(in) :: desired_normal(3)
      integer, intent(inout) :: i1, i2, i3
    
      double precision :: v1(3), v2(3), ntri(3), dotv
    
      v1 = p2 - p1
      v2 = p3 - p1
    
      call cross_product(v1, v2, ntri)
      dotv = dot_product(ntri, desired_normal)
    
      if (dotv < 0.0d0) then
        ! swap i2 and i3
        i2 = i2 + i3
        i3 = i2 - i3
        i2 = i2 - i3
      end if
    
    end subroutine orient_triangle_outward

    subroutine merge_one_face_mesh(face_id, nnode_local, xy_local, ntri_local, tri_local, &
      tol, nnode_box, nodes_box, nface_box, faces_box)
      implicit none
      integer, intent(in) :: face_id
      integer, intent(in) :: nnode_local, ntri_local
      double precision, intent(in) :: xy_local(2,nnode_local)
      integer, intent(in) :: tri_local(3,ntri_local)
      double precision, intent(in) :: tol

      integer, intent(inout) :: nnode_box, nface_box
      double precision, intent(inout) :: nodes_box(:,:)
      integer, intent(inout) :: faces_box(:,:)

      integer :: i, t
      integer, allocatable :: local_to_global(:)
      integer :: i1, i2, i3
      double precision :: p(3), p1(3), p2(3), p3(3)
      double precision :: desired_normal(3)

      allocate(local_to_global(nnode_local))

      ! Map local nodes to global nodes
      do i = 1, nnode_local
      call map_face_node_to_3d(face_id, xy_local(:,i), p)
      call find_or_add_global_node(p, tol, nnode_box, nodes_box, local_to_global(i))
      end do

      call get_face_outward_normal(face_id, desired_normal)

      ! Add face triangles
      do t = 1, ntri_local
      i1 = local_to_global(tri_local(1,t))
      i2 = local_to_global(tri_local(2,t))
      i3 = local_to_global(tri_local(3,t))

      p1 = nodes_box(:,i1)
      p2 = nodes_box(:,i2)
      p3 = nodes_box(:,i3)

      call orient_triangle_outward(p1, p2, p3, desired_normal, i1, i2, i3)

      nface_box = nface_box + 1
      faces_box(1,nface_box) = i1
      faces_box(2,nface_box) = i2
      faces_box(3,nface_box) = i3
      end do

      deallocate(local_to_global)

    end subroutine merge_one_face_mesh

    subroutine build_standard_box_boundary_mesh(tol, nnode_box, nodes_box, nface_box, faces_box)
      implicit none
      double precision, intent(in) :: tol
      integer, intent(out) :: nnode_box, nface_box
      double precision, allocatable, intent(out) :: nodes_box(:,:)
      integer, allocatable, intent(out) :: faces_box(:,:)
    
      integer :: nnode1, nnode2, nnode3
      integer :: ntri1, ntri2, ntri3
      double precision, allocatable :: xy1(:,:), xy2(:,:), xy3(:,:)
      integer, allocatable :: tri1(:,:), tri2(:,:), tri3(:,:)
    
      integer :: max_nodes, max_faces
      double precision, allocatable :: nodes_tmp(:,:)
      integer, allocatable :: faces_tmp(:,:)
    
      ! ------------------------------------------
      ! Read Triangle results for face1, face2, face3
      ! ------------------------------------------
      call read_triangle_2d_mesh('face1', nnode1, xy1, ntri1, tri1)
      call read_triangle_2d_mesh('face2', nnode2, xy2, ntri2, tri2)
      call read_triangle_2d_mesh('face3', nnode3, xy3, ntri3, tri3)
    
      ! Upper bounds before node merging:
      ! each of face1/2/3 is duplicated to make min/max pair
      max_nodes = 2*(nnode1 + nnode2 + nnode3)
      max_faces = 2*(ntri1  + ntri2  + ntri3)
    
      allocate(nodes_tmp(3,max_nodes))
      allocate(faces_tmp(3,max_faces))
    
      nnode_box = 0
      nface_box = 0
    
      ! ------------------------------------------
      ! Merge all 6 faces
      ! face1 -> x_min
      ! face2 -> y_min
      ! face3 -> z_min
      ! face4 -> x_max
      ! face5 -> y_max
      ! face6 -> z_max
      ! ------------------------------------------
      call merge_one_face_mesh(1, nnode1, xy1, ntri1, tri1, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
      call merge_one_face_mesh(2, nnode2, xy2, ntri2, tri2, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
      call merge_one_face_mesh(3, nnode3, xy3, ntri3, tri3, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
    
      call merge_one_face_mesh(4, nnode1, xy1, ntri1, tri1, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
      call merge_one_face_mesh(5, nnode2, xy2, ntri2, tri2, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
      call merge_one_face_mesh(6, nnode3, xy3, ntri3, tri3, tol, nnode_box, nodes_tmp, nface_box, faces_tmp)
    
      ! ------------------------------------------
      ! Shrink to final size
      ! ------------------------------------------
      allocate(nodes_box(3,nnode_box))
      allocate(faces_box(3,nface_box))
    
      nodes_box = nodes_tmp(:,1:nnode_box)
      faces_box = faces_tmp(:,1:nface_box)
    
      deallocate(nodes_tmp)
      deallocate(faces_tmp)
    
      deallocate(xy1, xy2, xy3)
      deallocate(tri1, tri2, tri3)

      ! Remove temporary Triangle files for face1, face2, face3
      call execute_command_line('rm -f face1.node face1.1.node face1.1.ele face1.1.edge')
      call execute_command_line('rm -f face2.node face2.1.node face2.1.ele face2.1.edge')
      call execute_command_line('rm -f face3.node face3.1.node face3.1.ele face3.1.edge')
    
    end subroutine build_standard_box_boundary_mesh


    subroutine map_standard_box_to_cell(cell, nnode_box, nodes_box, nface_box, faces_box, &
      nnode_cell, nodes_cell, nface_cell, faces_cell)
      implicit none
      double precision, intent(in) :: cell(3,3)
      integer, intent(in) :: nnode_box, nface_box
      double precision, intent(in) :: nodes_box(3,nnode_box)
      integer, intent(in) :: faces_box(3,nface_box)

      integer, intent(out) :: nnode_cell, nface_cell
      double precision, allocatable, intent(out) :: nodes_cell(:,:)
      integer, allocatable, intent(out) :: faces_cell(:,:)

      integer :: i
      double precision :: x, y, z

      nnode_cell = nnode_box
      nface_cell = nface_box

      allocate(nodes_cell(3,nnode_cell))
      allocate(faces_cell(3,nface_cell))

      ! Faces are unchanged: only node coordinates are mapped
      faces_cell = faces_box

      ! Map each standard-box node:
      ! r = (x/2)*a1 + (y/2)*a2 + (z/2)*a3
      do i = 1, nnode_box
      x = nodes_box(1,i)
      y = nodes_box(2,i)
      z = nodes_box(3,i)

      nodes_cell(:,i) = 0.5d0 * ( x*cell(:,1) + y*cell(:,2) + z*cell(:,3) )
      end do

    end subroutine map_standard_box_to_cell

    subroutine shift_boundary_mesh(shift_vec, nnode, nodes)
      implicit none
      double precision, intent(in) :: shift_vec(3)
      integer, intent(in) :: nnode
      double precision, intent(inout) :: nodes(3,nnode)
    
      integer :: i
    
      do i = 1, nnode
        nodes(:,i) = nodes(:,i) + shift_vec
      end do
    
    end subroutine shift_boundary_mesh

    subroutine shift_centered_cell_to_origin(cell, nnode, nodes)
      implicit none
      double precision, intent(in) :: cell(3,3)
      integer, intent(in) :: nnode
      double precision, intent(inout) :: nodes(3,nnode)
    
      double precision :: shift_vec(3)
    
      shift_vec = 0.5d0 * (cell(:,1) + cell(:,2) + cell(:,3))
      call shift_boundary_mesh(shift_vec, nnode, nodes)
    
    end subroutine shift_centered_cell_to_origin


    subroutine invert_3x3_matrix(a, ainv, det, ok)
      implicit none
      double precision, intent(in)  :: a(3,3)
      double precision, intent(out) :: ainv(3,3)
      double precision, intent(out) :: det
      logical, intent(out) :: ok
    
      det = a(1,1)*(a(2,2)*a(3,3)-a(2,3)*a(3,2)) &
          - a(1,2)*(a(2,1)*a(3,3)-a(2,3)*a(3,1)) &
          + a(1,3)*(a(2,1)*a(3,2)-a(2,2)*a(3,1))
    
      if (abs(det) < 1.0d-14) then
        ok = .false.
        ainv = 0.0d0
        return
      end if
    
      ainv(1,1) =  (a(2,2)*a(3,3)-a(2,3)*a(3,2))/det
      ainv(1,2) = -(a(1,2)*a(3,3)-a(1,3)*a(3,2))/det
      ainv(1,3) =  (a(1,2)*a(2,3)-a(1,3)*a(2,2))/det
    
      ainv(2,1) = -(a(2,1)*a(3,3)-a(2,3)*a(3,1))/det
      ainv(2,2) =  (a(1,1)*a(3,3)-a(1,3)*a(3,1))/det
      ainv(2,3) = -(a(1,1)*a(2,3)-a(1,3)*a(2,1))/det
    
      ainv(3,1) =  (a(2,1)*a(3,2)-a(2,2)*a(3,1))/det
      ainv(3,2) = -(a(1,1)*a(3,2)-a(1,2)*a(3,1))/det
      ainv(3,3) =  (a(1,1)*a(2,2)-a(1,2)*a(2,1))/det
    
      ok = .true.
    
    end subroutine invert_3x3_matrix

    ! subroutine wrap_fractional_01(f)
    !   implicit none
    !   double precision, intent(inout) :: f
    !   double precision, parameter :: tol = 1.0d-10
    
    !   f = f - floor(f)
    
    !   if (f < 0.0d0) f = f + 1.0d0
    !   if (f >= 1.0d0) f = f - 1.0d0
    
    !   ! Make periodic endpoints consistent
    !   if (abs(f - 1.0d0) < tol) f = 0.0d0
    !   if (abs(f) < tol) f = 0.0d0
    
    ! end subroutine wrap_fractional_01

    subroutine wrap_fractional_centered(f)
      implicit none
      double precision, intent(inout) :: f
      double precision, parameter :: tol = 1.0d-10
    
      ! Wrap into [-0.5, 0.5)
      f = f - dnint(f)
    
      if (f >= 0.5d0 - tol) f = f - 1.0d0
      if (f < -0.5d0 - tol) f = f + 1.0d0
    
      if (abs(f) < tol) f = 0.0d0
    
    end subroutine wrap_fractional_centered

    ! subroutine circular_mean_fractional(n, fvals, fmean)
    !   implicit none
    !   integer, intent(in) :: n
    !   double precision, intent(in) :: fvals(n)
    !   double precision, intent(out) :: fmean
    
    !   integer :: i
    !   double precision :: theta, csum, ssum
    !   double precision, parameter :: twopi = 6.28318530717958647692d0
    !   double precision, parameter :: tol = 1.0d-10
    
    !   csum = 0.0d0
    !   ssum = 0.0d0
    
    !   do i = 1, n
    !     theta = twopi * fvals(i)
    !     csum = csum + cos(theta)
    !     ssum = ssum + sin(theta)
    !   end do
    
    !   theta = atan2(ssum, csum)
    
    !   if (theta < 0.0d0) theta = theta + twopi
    
    !   fmean = theta / twopi
    !   call wrap_fractional_01(fmean)
    
    !   ! Canonicalize periodic endpoint: 1 == 0
    !   if (abs(fmean - 1.0d0) < tol) fmean = 0.0d0
    !   if (abs(fmean) < tol) fmean = 0.0d0
    
    ! end subroutine circular_mean_fractional


    subroutine nearest_image_to_center(cell, frac_in, center_frac, frac_out)
      implicit none
      double precision, intent(in)  :: cell(3,3)
      double precision, intent(in)  :: frac_in(3)
      double precision, intent(in)  :: center_frac(3)
      double precision, intent(out) :: frac_out(3)
    
      integer :: n1, n2, n3
      double precision :: trial(3), dcart(3)
      double precision :: best_norm2, norm2
    
      best_norm2 = huge(1.0d0)
      frac_out = frac_in
    
      do n1 = -1, 1
        do n2 = -1, 1
          do n3 = -1, 1
            trial(1) = frac_in(1) + dble(n1)
            trial(2) = frac_in(2) + dble(n2)
            trial(3) = frac_in(3) + dble(n3)
    
            dcart = matmul(cell, trial - center_frac)
            norm2 = dot_product(dcart, dcart)
    
            if (norm2 < best_norm2) then
              best_norm2 = norm2
              frac_out = trial
            end if
          end do
        end do
      end do
    
    end subroutine nearest_image_to_center

    ! subroutine compute_atomic_center_in_cell(cell, nat, pos, center_frac, center_cart)
    !   implicit none
    !   double precision, intent(in) :: cell(3,3)
    !   integer, intent(in) :: nat
    !   double precision, intent(in) :: pos(3,nat)
    
    !   double precision, intent(out) :: center_frac(3)
    !   double precision, intent(out) :: center_cart(3)
    
    !   double precision :: cell_inv(3,3), det
    !   double precision, allocatable :: frac(:,:)
    !   double precision, allocatable :: fx(:), fy(:), fz(:)
    !   logical :: ok
    !   integer :: i
    
    !   call invert_3x3_matrix(cell, cell_inv, det, ok)
    !   if (.not. ok) then
    !     print *, 'Error: CELL_PARAMETERS matrix is singular in compute_atomic_center_in_cell'
    !     stop
    !   end if
    
    !   allocate(frac(3,nat))
    !   allocate(fx(nat), fy(nat), fz(nat))
    
    !   do i = 1, nat
    !     frac(:,i) = matmul(cell_inv, pos(:,i))
    !     call wrap_fractional_01(frac(1,i))
    !     call wrap_fractional_01(frac(2,i))
    !     call wrap_fractional_01(frac(3,i))
    
    !     fx(i) = frac(1,i)
    !     fy(i) = frac(2,i)
    !     fz(i) = frac(3,i)
    !   end do
    
    !   call circular_mean_fractional(nat, fx, center_frac(1))
    !   call circular_mean_fractional(nat, fy, center_frac(2))
    !   call circular_mean_fractional(nat, fz, center_frac(3))
    
    !   center_cart = matmul(cell, center_frac)
    
    !   deallocate(frac)
    !   deallocate(fx, fy, fz)
    
    ! end subroutine compute_atomic_center_in_cell

    ! subroutine compute_atomic_center_in_cell(cell, nat, pos, center_frac, center_cart)
    !   implicit none
    !   double precision, intent(in) :: cell(3,3)
    !   integer, intent(in) :: nat
    !   double precision, intent(in) :: pos(3,nat)
    
    !   double precision, intent(out) :: center_frac(3)
    !   double precision, intent(out) :: center_cart(3)
    
    !   double precision :: cell_inv(3,3), det
    !   double precision, allocatable :: frac(:,:)
    !   double precision :: ref(3), delta(3)
    !   logical :: ok
    !   integer :: i
    
    !   call invert_3x3_matrix(cell, cell_inv, det, ok)
    !   if (.not. ok) then
    !     print *, 'Error: CELL_PARAMETERS matrix is singular in compute_atomic_center_in_cell'
    !     stop
    !   end if
    
    !   allocate(frac(3,nat))
    
    !   ! Convert to fractional coordinates and wrap into centered cell [-0.5,0.5)
    !   do i = 1, nat
    !     frac(:,i) = matmul(cell_inv, pos(:,i))
    !     call wrap_fractional_centered(frac(1,i))
    !     call wrap_fractional_centered(frac(2,i))
    !     call wrap_fractional_centered(frac(3,i))
    !   end do
    
    !   ! Use atom 1 as reference and unwrap all other atoms to the nearest image
    !   ref = frac(:,1)
    
    !   do i = 2, nat
    !     delta = frac(:,i) - ref
    
    !     call wrap_fractional_centered(delta(1))
    !     call wrap_fractional_centered(delta(2))
    !     call wrap_fractional_centered(delta(3))
    
    !     frac(:,i) = ref + delta
    !   end do
    
    !   ! Arithmetic mean in the unwrapped centered fractional coordinates
    !   center_frac = 0.0d0
    !   do i = 1, nat
    !     center_frac = center_frac + frac(:,i)
    !   end do
    !   center_frac = center_frac / dble(nat)
    
    !   ! Keep final center in centered convention too
    !   call wrap_fractional_centered(center_frac(1))
    !   call wrap_fractional_centered(center_frac(2))
    !   call wrap_fractional_centered(center_frac(3))
    
    !   center_cart = matmul(cell, center_frac)
    
    !   deallocate(frac)
    
    ! end subroutine compute_atomic_center_in_cell

    subroutine compute_atomic_center_in_cell(cell, nat, pos, center_frac, center_cart)
      implicit none
      double precision, intent(in) :: cell(3,3)
      integer, intent(in) :: nat
      double precision, intent(in) :: pos(3,nat)
    
      double precision, intent(out) :: center_frac(3)
      double precision, intent(out) :: center_cart(3)
    
      double precision :: cell_inv(3,3), det
      double precision, allocatable :: frac_raw(:,:), frac_adj(:,:)
      double precision :: center_old(3), center_new(3)
      double precision :: diff_cart(3)
      double precision :: tol
      logical :: ok
      integer :: i, iter, maxiter
    
      call invert_3x3_matrix(cell, cell_inv, det, ok)
      if (.not. ok) then
        print *, 'Error: CELL_PARAMETERS matrix is singular in compute_atomic_center_in_cell'
        stop
      end if
    
      allocate(frac_raw(3,nat))
      allocate(frac_adj(3,nat))
    
      ! Raw fractional coordinates, no wrapping
      do i = 1, nat
        frac_raw(:,i) = matmul(cell_inv, pos(:,i))
      end do
    
      ! Initial guess: simple arithmetic mean of raw fractional coordinates
      center_old = 0.0d0
      do i = 1, nat
        center_old = center_old + frac_raw(:,i)
      end do
      center_old = center_old / dble(nat)
    
      tol = 1.0d-12
      maxiter = 50
    
      do iter = 1, maxiter
    
        ! For current center, choose the nearest image of every atom
        do i = 1, nat
          call nearest_image_to_center(cell, frac_raw(:,i), center_old, frac_adj(:,i))
        end do
    
        ! Recompute mean
        center_new = 0.0d0
        do i = 1, nat
          center_new = center_new + frac_adj(:,i)
        end do
        center_new = center_new / dble(nat)
    
        diff_cart = matmul(cell, center_new - center_old)
        if (sqrt(dot_product(diff_cart, diff_cart)) < tol) exit
    
        center_old = center_new
      end do
    
      center_frac = center_new
      center_cart = matmul(cell, center_frac)
    
      deallocate(frac_raw)
      deallocate(frac_adj)
    
    end subroutine compute_atomic_center_in_cell



    subroutine shift_mapped_cell_to_enclose_atoms(cell, nat_atoms, atom_pos, nnode_cell, nodes_cell, shift_vec)
      implicit none
      double precision, intent(in) :: cell(3,3)
      integer, intent(in) :: nat_atoms
      double precision, intent(in) :: atom_pos(3,nat_atoms)
      integer, intent(in) :: nnode_cell
      double precision, intent(inout) :: nodes_cell(3,nnode_cell)
    
      double precision, intent(out) :: shift_vec(3)
    
      double precision :: center_frac(3), center_cart(3)
    
      call compute_atomic_center_in_cell(cell, nat_atoms, atom_pos, center_frac, center_cart)
    
      shift_vec = center_cart
    
      call shift_boundary_mesh(shift_vec, nnode_cell, nodes_cell)
    
    end subroutine shift_mapped_cell_to_enclose_atoms




    subroutine read_muffin_nodes(core_id, nmuffin, point_muffin)
      implicit none
      integer, intent(in) :: core_id
      integer, intent(out) :: nmuffin
      double precision, allocatable, intent(out) :: point_muffin(:,:)
    
      character(len=1024) :: dir
      character(len=32) :: charI
      character(len=2048) :: fname
      integer :: lenv, stat
      integer :: unit, ios
      integer :: ii, dummy
    
      call get_environment_variable('QUASARROOT', dir, lenv, stat)
      if (stat /= 0) then
        print *, 'QUASARROOT environment variable must be defined first!'
        stop
      end if
    
      write(charI,'(I0)') core_id
      fname = trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n'
    
      unit = 301
      open(unit=unit, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot open muffin node file ', trim(fname)
        stop
      end if
    
      read(unit, *, iostat=ios) nmuffin
      if (ios /= 0) then
        print *, 'Error reading header of ', trim(fname)
        stop
      end if
    
      allocate(point_muffin(3,nmuffin))
    
      do ii = 1, nmuffin
        read(unit, *, iostat=ios) dummy, point_muffin(1,ii), point_muffin(2,ii), point_muffin(3,ii)
        if (ios /= 0) then
          print *, 'Error reading muffin node line in ', trim(fname)
          stop
        end if
      end do
    
      close(unit)
    
    end subroutine read_muffin_nodes

    subroutine read_muffin_faces(core_id, nface_muffin, face_muffin)
      implicit none
      integer, intent(in) :: core_id
      integer, intent(out) :: nface_muffin
      integer, allocatable, intent(out) :: face_muffin(:,:)
    
      character(len=1024) :: dir
      character(len=32) :: charI
      character(len=2048) :: fname
      integer :: lenv, stat
      integer :: unit, ios
      integer :: ii, dummy
    
      call get_environment_variable('QUASARROOT', dir, lenv, stat)
      if (stat /= 0) then
        print *, 'QUASARROOT environment variable must be defined first!'
        stop
      end if
    
      write(charI,'(I0)') core_id
      fname = trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3f'
    
      unit = 302
      open(unit=unit, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
        print *, 'Error: cannot open muffin face file ', trim(fname)
        stop
      end if
    
      read(unit, *, iostat=ios) nface_muffin
      if (ios /= 0) then
        print *, 'Error reading header of ', trim(fname)
        stop
      end if
    
      allocate(face_muffin(3,nface_muffin))
    
      do ii = 1, nface_muffin
        read(unit, *, iostat=ios) dummy, face_muffin(1,ii), face_muffin(2,ii), face_muffin(3,ii)
        face_muffin(1,ii)=face_muffin(1,ii)+1
        face_muffin(2,ii)=face_muffin(2,ii)+1
        face_muffin(3,ii)=face_muffin(3,ii)+1
        if (ios /= 0) then
          print *, 'Error reading muffin face line in ', trim(fname)
          stop
        end if
      end do
    
      close(unit)
    
    end subroutine read_muffin_faces


    subroutine read_muffin_mesh(core_id, nmuffin, point_muffin, nface_muffin, face_muffin)
      implicit none
      integer, intent(in) :: core_id
      integer, intent(out) :: nmuffin, nface_muffin
      double precision, allocatable, intent(out) :: point_muffin(:,:)
      integer, allocatable, intent(out) :: face_muffin(:,:)
    
      call read_muffin_nodes(core_id, nmuffin, point_muffin)
      call read_muffin_faces(core_id, nface_muffin, face_muffin)
    
    end subroutine read_muffin_mesh

    subroutine append_one_atom_muffin(atom_pos, nmuffin, point_muffin, nface_muffin, face_muffin, &
      nnode_total, nodes_total, nface_total, faces_total, alpha)
      implicit none
      double precision, intent(in) :: atom_pos(3)
      integer, intent(in) :: nmuffin, nface_muffin
      double precision, intent(in) :: point_muffin(3,nmuffin)
      integer, intent(in) :: face_muffin(3,nface_muffin)

      integer, intent(inout) :: nnode_total, nface_total
      double precision, allocatable, intent(inout) :: nodes_total(:,:)
      integer, allocatable, intent(inout) :: faces_total(:,:)
      double precision, intent(in) :: alpha

      double precision, allocatable :: new_nodes(:,:)
      integer, allocatable :: new_faces(:,:)
      integer :: old_nnode, old_nface
      integer :: i
      integer :: node_offset

      old_nnode = nnode_total
      old_nface = nface_total
      node_offset = old_nnode

      allocate(new_nodes(3, old_nnode + nmuffin))
      allocate(new_faces(3, old_nface + nface_muffin))

      ! Copy old mesh
      if (old_nnode > 0) new_nodes(:,1:old_nnode) = nodes_total(:,1:old_nnode)
      if (old_nface > 0) new_faces(:,1:old_nface) = faces_total(:,1:old_nface)

      ! Append shifted muffin nodes
      do i = 1, nmuffin
      new_nodes(:, old_nnode + i) = point_muffin(:,i) * alpha + atom_pos
      end do

      ! Append shifted muffin faces
      do i = 1, nface_muffin
      new_faces(1, old_nface + i) = face_muffin(1,i) + node_offset
      new_faces(2, old_nface + i) = face_muffin(2,i) + node_offset
      new_faces(3, old_nface + i) = face_muffin(3,i) + node_offset
      end do

      if (allocated(nodes_total)) deallocate(nodes_total)
      if (allocated(faces_total)) deallocate(faces_total)

      allocate(nodes_total(3, old_nnode + nmuffin))
      allocate(faces_total(3, old_nface + nface_muffin))

      nodes_total = new_nodes
      faces_total = new_faces

      nnode_total = old_nnode + nmuffin
      nface_total = old_nface + nface_muffin

      deallocate(new_nodes)
      deallocate(new_faces)

    end subroutine append_one_atom_muffin

    subroutine add_all_atom_muffins_to_unitcell_mesh(nat, symbols, atom_pos, &
      nnode_cell, nodes_cell, nface_cell, faces_cell, &
      nnode_total, nodes_total, nface_total, faces_total, alpha)
      implicit none
      integer, intent(in) :: nat
      character(len=2), intent(in) :: symbols(nat)
      double precision, intent(in) :: atom_pos(3,nat)

      integer, intent(in) :: nnode_cell, nface_cell
      double precision, intent(in) :: nodes_cell(3,nnode_cell)
      integer, intent(in) :: faces_cell(3,nface_cell)

      integer, intent(out) :: nnode_total, nface_total
      double precision, allocatable, intent(out) :: nodes_total(:,:)
      integer, allocatable, intent(out) :: faces_total(:,:)
      double precision, intent(in) :: alpha

      integer :: i, core_id
      integer :: nmuffin, nface_muffin
      double precision, allocatable :: point_muffin(:,:)
      integer, allocatable :: face_muffin(:,:)

      ! Start from the unit-cell boundary mesh
      nnode_total = nnode_cell
      nface_total = nface_cell

      allocate(nodes_total(3,nnode_cell))
      allocate(faces_total(3,nface_cell))

      nodes_total = nodes_cell
      faces_total = faces_cell

      do i = 1, nat
      call find_atom_core_id(symbols(i), core_id)

      ! print *,core_id

      call read_muffin_mesh(core_id, nmuffin, point_muffin, nface_muffin, face_muffin)

      ! print *,atom_pos(:,i)

      call append_one_atom_muffin(atom_pos(:,i), nmuffin, point_muffin, nface_muffin, face_muffin, &
      nnode_total, nodes_total, nface_total, faces_total, alpha)

      deallocate(point_muffin)
      deallocate(face_muffin)
      end do

      ! stop

    end subroutine add_all_atom_muffins_to_unitcell_mesh

    ! ! 1-based indexing
    ! subroutine write_tetgen_poly(filename, nnode, nodes, nface, faces)
    !   implicit none
    !   character(len=*), intent(in) :: filename
    !   integer, intent(in) :: nnode, nface
    !   double precision, intent(in) :: nodes(3,nnode)
    !   integer, intent(in) :: faces(3,nface)
    
    !   integer :: unit, i
    
    !   unit = 401
    !   open(unit=unit, file=trim(filename), status='replace', action='write')
    
    !   write(unit,'(A)') '# part 1: node list'
    !   write(unit,'(I0,1X,I0,1X,I0,1X,I0)') nnode, 3, 0, 1
    !   do i = 1, nnode
    !     write(unit,'(I8,3(1X,ES24.16),1X,I0)') i, nodes(1,i), nodes(2,i), nodes(3,i), 1
    !   end do
    
    !   write(unit,'(A)') '# part 2: facet list'
    !   write(unit,'(I0,1X,I0)') nface, 0
    !   do i = 1, nface
    !     write(unit,'(A)') '1  0  1'
    !     write(unit,'(I0,3(1X,I0))') 3, faces(1,i), faces(2,i), faces(3,i)
    !   end do
    
    !   write(unit,'(A)') '# part 3: hole list'
    !   write(unit,'(I0)') 0
    
    !   write(unit,'(A)') '# part 4: region list'
    !   write(unit,'(I0)') 0
    
    !   close(unit)
    
    ! end subroutine write_tetgen_poly


    ! 0-based indexing
    subroutine write_tetgen_poly(filename, nnode, nodes, nface, faces)
      implicit none
      character(len=*), intent(in) :: filename
      integer, intent(in) :: nnode, nface
      double precision, intent(in) :: nodes(3,nnode)
      integer, intent(in) :: faces(3,nface)
    
      integer :: unit, i
    
      unit = 401
      open(unit=unit, file=trim(filename), status='replace', action='write')
    
      write(unit,'(A)') '# part 1: node list'
      write(unit,'(I0,1X,I0,1X,I0,1X,I0)') nnode, 3, 0, 1
    
      ! 0-based node indexing
      do i = 1, nnode
        write(unit,'(I8,3(1X,ES24.16),1X,I0)') i-1, nodes(1,i), nodes(2,i), nodes(3,i), 1
      end do
    
      write(unit,'(A)') '# part 2: facet list'
      write(unit,'(I0,1X,I0)') nface, 0
    
      ! faces(:,:) are stored internally as 1-based Fortran indices,
      ! so subtract 1 when writing them out
      do i = 1, nface
        write(unit,'(A)') '1  0  1'
        write(unit,'(I0,3(1X,I0))') 3, faces(1,i)-1, faces(2,i)-1, faces(3,i)-1
      end do
    
      write(unit,'(A)') '# part 3: hole list'
      write(unit,'(I0)') 0
    
      write(unit,'(A)') '# part 4: region list'
      write(unit,'(I0)') 0
    
      close(unit)
    
    end subroutine write_tetgen_poly





    subroutine build_unitcell_mesh(infile)
        implicit none
        character(len=*), intent(in) :: infile

        ! integer :: i
        ! double precision :: vv

        double precision :: cell(3,3)
        integer :: layers(3),mesh_grid(3)
        integer :: nat

        character(len=2), allocatable :: symbols(:)
        double precision, allocatable :: pos(:,:)

        integer :: nnode_box, nface_box
        double precision, allocatable :: nodes_box(:,:)
        integer, allocatable :: faces_box(:,:)
        double precision :: merge_tol

        integer :: nnode_cell, nface_cell
        double precision, allocatable :: nodes_cell(:,:)
        integer, allocatable :: faces_cell(:,:)

        double precision :: shift_vec(3)

        integer :: nnode_total, nface_total
        double precision, allocatable :: nodes_total(:,:)
        integer, allocatable :: faces_total(:,:)



        ! -------------------------------------------------
        ! 1. Read input
        ! -------------------------------------------------
        call read_bands_input(infile, cell, layers, mesh_grid, nat, symbols, pos)

        ! -------------------------------------------------
        ! 2. Build standard empty box's boundary mesh
        ! -------------------------------------------------
        call write_standard_box_face_nodes(mesh_grid(1), mesh_grid(2), mesh_grid(3), layers)

        merge_tol = 1.0d-10
        call build_standard_box_boundary_mesh(merge_tol, nnode_box, nodes_box, nface_box, faces_box)

        print *, 'Standard box boundary mesh:'
        print *, '  Number of boundary nodes = ', nnode_box
        print *, '  Number of boundary faces = ', nface_box

        ! -------------------------------------------------
        ! 3. Map standard empty box into a primitive cell provided by .bands.in file
        ! -------------------------------------------------
        call map_standard_box_to_cell(cell, nnode_box, nodes_box, nface_box, faces_box, &
        nnode_cell, nodes_cell, nface_cell, faces_cell)

        ! -------------------------------------------------
        ! 4. Shift mapped cell to enclose atoms
        ! -------------------------------------------------
        call shift_mapped_cell_to_enclose_atoms(cell, nat, pos, nnode_cell, nodes_cell, shift_vec)

        print *, 'Shift vector applied to mapped cell: ', shift_vec

        ! ! .poly file testing
        ! call write_tetgen_poly(trim(infile)//'_unitcell.poly', nnode_cell, nodes_cell, nface_cell, faces_cell)


        ! -------------------------------------------------
        ! 5. Add all atom muffin to Unitcell mesh and write .poly file
        ! -------------------------------------------------
        call add_all_atom_muffins_to_unitcell_mesh(nat, symbols, pos, &
                                           nnode_cell, nodes_cell, nface_cell, faces_cell, &
                                           nnode_total, nodes_total, nface_total, faces_total, 1.0d0) ! alpha is scaling factor to muffin size

        call write_tetgen_poly(trim(infile)//'_unitcell.poly', nnode_total, nodes_total, nface_total, faces_total)

        print *, 'Final .poly mesh data:'
        print *, '  Total nodes = ', nnode_total
        print *, '  Total faces = ', nface_total

        print *,'tetgen -pq'//trim(qtetgen)//'efkVY '//trim(infile)//'_unitcell.poly'
        call execute_command_line('tetgen -pq'//trim(qtetgen)//'efkVY '//trim(infile)//'_unitcell.poly')


    end subroutine build_unitcell_mesh

    subroutine write_gaussnodes_pxyz_file(infile)
      implicit none
      character(len=*), intent(in) :: infile

      integer :: i, ii, Nn, Ne, Nlocal, Nquadrature, dummy
      integer :: g01,g02,g03,g04

      double precision, allocatable :: point(:,:)
      integer, allocatable :: ele(:,:)

      double precision,dimension(3,3) :: J0_x
      double precision :: Jdet_x
      double precision,dimension(3,3) :: Jit_x


      Nlocal=4

      open(10,file=trim(infile)//'_unitcell.1.node',status='old')
      read(10,*) Nn
      allocate(point(1:Nn,1:3))
      do i=1,Nn
          read(10,*) dummy, point(i,1), point(i,2), point(i,3)
      enddo
      close(10)

      open(10,file=trim(infile)//'_unitcell.1.ele',status='old')
      read(10,*) Ne
      allocate(ele(1:Ne,1:Nlocal))
      do i=1,Ne
      read(10,*) dummy,g01,g02,g03,g04
      ele(i,1)=g01+1
      ele(i,2)=g02+1
      ele(i,3)=g03+1
      ele(i,4)=g04+1
      end do
      close(10)



      Nquadrature=11

      call gauss_quadrature_integral_3D(quadrature_3d,Nquadrature)
    
      allocate(gpoint(Nquadrature,3))
      allocate(gweight(Nquadrature))
      gpoint(:,:)=quadrature_3d%point(:,:)
      gweight(:)=quadrature_3d%weight(:)



      open(12,file=trim(infile)//'_unitcell.pxyz',status='replace')
      do i=1,Ne
          ! call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
          call jacobian_x(point(ele(i,1),:),point(ele(i,2),:),point(ele(i,3),:),point(ele(i,4),:),J0_x,Jdet_x,Jit_x)
          do ii=1,Nquadrature
              write(12,*) matmul(J0_x,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
          enddo
      enddo
      close(12)

    end subroutine write_gaussnodes_pxyz_file



end module preprocessing_x
