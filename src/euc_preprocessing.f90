program euc_preprocessing

    use tools
    use basisfunctions
    use preprocessing_x

    implicit none

    integer :: iarg,clen,stat
    character(len=:), allocatable :: bandsinput_filename



    !!!!! Can read up to 1 argument command line
    iarg = command_argument_count()

    if (iarg/=1) then
        print *,'*** only 1 argument possible'
        stop
    end if

    allocate(character(len=50) :: bandsinput_filename)
    call get_command_argument(1,bandsinput_filename,clen,stat) ! name of the unitcell file


    ! generate cluster -- .xyz file
    call build_cluster(bandsinput_filename)

    ! generate unit-cell mesh -- .poly/.node/.ele/.edge/.face/.vtk
    call build_unitcell_mesh(bandsinput_filename)

    ! generate gaussnodes for later interpolation -- .pxyz file
    call write_gaussnodes_pxyz_file(bandsinput_filename)



end program