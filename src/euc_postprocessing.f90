program euc_postprocessing

    use tools
    use basisfunctions
    use preprocessing_x
    use postprocessing_x
    ! use nlfeast_sigma

    use mpi

    implicit none

    ! include 'mpif.h'

    integer :: iarg,clen,stat!,nb_unitcell_integer,nbat_in_unitcell_integer
    ! character(len=:), allocatable :: file_id,file_name,charI,name,name_unitcell,dgr_fem,line,meanfield,gw_sigma,bse
    ! character(len=:), allocatable :: file_id2,nb_unitcell_string,nbat_in_unitcell_string

    character(len=:), allocatable :: bandsinput_filename,pxyz_interpolated_filename,psi_filename
    character(len=:), allocatable :: bands_output_filename

    ! parameters required by read input file
    double precision :: cell(3,3)
    integer :: layers(3),mesh_grid(3)
    integer :: nat
    character(len=2), allocatable :: symbols(:)
    double precision, allocatable :: pos(:,:)
    logical :: DO_PASSIVATION, NONLOCAL

    character(len=16) :: dgr_fem, N_gauss
    integer :: feast_M0
    double precision :: feast_Emin, feast_Emax

    double precision :: center_frac(3), center_cart(3)
    double precision :: shift_vec(3)


    ! mesh
    integer :: i,j,k,l,ii,jj,kk,ll,m,n
    integer :: Nn,Nnn,Nnn_prime,Ne,Nlocal,Nquadrature,Nbc,Nbc2,Nee,N_lc
    integer :: Nnn_vertex,Nnn_edge,Nnn_face,Nnn_vertex2
    integer :: degree


    ! Hamiltonian assembly
    double precision, dimension(:), allocatable :: V,V_i,Vxc,Vh_nessie,Veff,Vh
    integer :: nnz


    ! k-path calculation
    character(len=32) :: k_mode
    integer :: nk_path_nodes, Nk
    double precision, allocatable :: k_path_xyz(:,:)
    integer, allocatable :: k_path_npts(:)
    double precision, allocatable :: kx(:), ky(:), kz(:)

    double precision, allocatable :: kx_frac(:), ky_frac(:), kz_frac(:)
    double precision, allocatable :: kx_cart(:), ky_cart(:), kz_cart(:)
    double precision :: bcell(3,3), omega

    integer :: Nk1,Nk2,Nk3,Nk4
    double precision,dimension(:,:),allocatable :: kpoints
    double precision :: ik,k2,lcx,lcy,lcz

    double precision,dimension(:,:),allocatable :: E_bands



    !!!! MPI parameters 
    integer :: code,rank,nb_procs

    double precision :: start_time,finish_time


    call MPI_INIT(code)
    ! call MPI_Init_thread(MPI_THREAD_FUNNELED, provided, code)
    ! if (provided < MPI_THREAD_FUNNELED) stop "Need MPI_THREAD_FUNNELED"

    call MPI_COMM_SIZE(MPI_COMM_WORLD,nb_procs,code)
    call MPI_COMM_RANK(MPI_COMM_WORLD,rank,code)

    start_time  = MPI_Wtime()



    

    !!!!! Command arguments: input prefix, local potential file, and optional wavefunction filename prefix
    iarg = command_argument_count()

    if (iarg < 2 .or. iarg > 3) then
        print *,'*** expected 2 arguments, or 3 when NONLOCAL=.true.'
        stop
    end if

    allocate(character(len=50) :: bandsinput_filename)
    allocate(character(len=150) :: pxyz_interpolated_filename)
    allocate(character(len=150) :: psi_filename)
    call get_command_argument(1,bandsinput_filename,clen,stat) ! name of the unitcell file
    call get_command_argument(2,pxyz_interpolated_filename,clen,stat) ! name of the unitcell file
    psi_filename = ''
    if (iarg == 3) then
        call get_command_argument(3,psi_filename,clen,stat) ! common filename for wavefunction files
    end if

    bands_output_filename = trim(bandsinput_filename)//'_bands.dat'


    call read_bands_input(bandsinput_filename, cell, layers, mesh_grid, nat, symbols, pos, DO_PASSIVATION, &
                        dgr_fem, N_gauss, feast_M0, feast_Emin, feast_Emax, nonlocal_exchange=NONLOCAL)

    if (NONLOCAL .and. iarg /= 3) then
        print *,'*** NONLOCAL=.true. requires a third argument with the wavefunction filename prefix'
        stop
    end if

    ! print *,dgr_fem
    ! print *,N_gauss
    ! print *,feast_M0
    ! print *,feast_Emin
    ! print *,feast_Emax

    if (dgr_fem=='p2') then
        Nlocal = 10
        degree = 2
    else if (dgr_fem=='p3') then
        Nlocal = 20
        degree = 3
    end if


    if (N_gauss=='default') then
        Nquadrature=11
    else !! Option: 11,5,10,14,15,24,31,45
        read(N_gauss,*,iostat=i) Nquadrature
    end if
    
    call gauss_quadrature_integral_3D(quadrature_3d,Nquadrature)
    
    allocate(gpoint(Nquadrature,3))
    allocate(gweight(Nquadrature))
    gpoint(:,:)=quadrature_3d%point(:,:)
    gweight(:)=quadrature_3d%weight(:)

    !!!!!! basisfunction module scalar dynamic allocation 
    allocate(Jdet,Jdet1,Jdet2,Jdet20)

    allocate(phi_p2(10))
    allocate(phi_p2_del(10,3))
    allocate(phi_p3(20))
    allocate(phi_p3_del(20,3))

    allocate(J0(3,3),Jit(3,3),J1(3,3),Jit1(3,3),J2(3,3),Jit2(3,3),J20(3,3),Jit20(3,3))
    allocate(p1_matrix(4,4))
    allocate(p2_matrix(10,10))
    allocate(p3_matrix(20,20))



    call set_higher_degree_polynomials(Nnn,Nee,Nlocal,point,ele,color,color_element,Nbc,Bc,bandsinput_filename,dgr_fem)
    call compute_atomic_center_in_cell(cell, nat, pos, center_frac, shift_vec)
    ! print *,shift_vec
    call set_periodic_boundary_mesh(Nn,Nnn,Ne,Nlocal,point,ele,ele_prime,ele_prime2,color,color2,Nbc,BC,Nbc2,BC2,Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee,cell,shift_vec)


    allocate(ele_pbc(Nee,Nlocal))
    allocate(ele_pbc_prime(Nee,Nlocal))
    j=0
    do i=1,Nee
        ele_pbc(i,:)=ele(i,:)
        ele_pbc_prime(i,:)=ele_prime(i,:)
    enddo
    


    !!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!! convert Angstrom to atomic unit
    !!!!!!!!!!!!!!!!!!!!!!!!!!
    point=point/bohr

    cell=cell/bohr

    ! do i=1,Nbat
    !     at(i)%c(:)=at(i)%c(:)/bohr
    ! enddo

    ! lc =lc /bohr
    ! ! lcx=lcx/bohr
    ! ! lcy=lcy/bohr
    ! ! lcz=lcz/bohr

    ! lcx=lcx/bohr

    ! print *,"Nn -", Nn,"Ne -",Ne
    ! print '(A,I8,A,I8)',"# of nodes -", Nn,"    # of elements -",Ne
    ! print '(A,I8)',"# of cluster boundary nodes -",Nbc
    if (rank==0) print '(A,I8,A,I8)',"# of unitcell nodes -",Nnn,"    # of unitcell elements -",Nee
    ! print '(A,I8)',"# of unitcell boundary nodes -",Nbc2
    if (rank==0) print '(A,I8)',"# of removed unitcell boundary nodes for PBC -",Nnn-Nnn_prime

    ! if (rank==0) print *,Nnn_vertex,Nnn_edge,Nnn_face






    open(10,file=trim(pxyz_interpolated_filename),status='old')
    allocate(Veff(1:Nee*Nquadrature))
    do i=1,Nee*Nquadrature
        read(10,*) Veff(i)
    enddo
    close(10)


    ! allocate(Veff(1:Nee*Nquadrature))
    ! Veff=0.0d0
    allocate(Vh(1:Nee*Nquadrature))
    Vh=0.0d0


    call assemble_Hamiltonian_matrix(Nnn,Nnn_prime,Nee,Nlocal,Nquadrature,Veff,Vh,ele_pbc,ele_pbc_prime,dgr_fem,&
    S_prime,H_prime,IA_pbc,JA_pbc,rank)

    nnz = IA_pbc(Nnn_prime+1)-1





    call read_bands_input(bandsinput_filename, cell, layers, mesh_grid, nat, symbols, pos, DO_PASSIVATION, &
                      k_mode=k_mode, nk_path_nodes=nk_path_nodes, &
                      k_path_xyz=k_path_xyz, k_path_npts=k_path_npts)
    
    cell=cell/bohr

    call build_kpath_arrays(nk_path_nodes, k_path_xyz, k_path_npts, Nk, kx_frac, ky_frac, kz_frac)

    call build_reciprocal_lattice(cell, bcell, omega)

    call convert_kpath_to_cartesian(bcell, Nk, kx_frac, ky_frac, kz_frac, kx_cart, ky_cart, kz_cart)


    allocate(kx(Nk),ky(Nk),kz(Nk))
    kx=kx_cart
    ky=ky_cart
    kz=kz_cart





    call compute_bands(Nnn_prime, Nee, Nlocal, Nquadrature, Nk, kx, ky, kz, &
                   feast_M0, feast_Emin, feast_Emax, &
                   H_prime, S_prime, IA_pbc, JA_pbc, &
                   ele_pbc, ele_pbc_prime, dgr_fem, E_bands, 1, &
                   bands_output_filename)
    


    call MPI_FINALIZE(code)

end program