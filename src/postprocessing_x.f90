module postprocessing_x

    use tools
    use basisfunctions
    ! use potentials
    ! use potentials_gw

    use mpi

    implicit none
    ! integer, parameter :: dp = kind(1.0d0)

    ! include 'mpif.h'

    

    contains



    subroutine assemble_Hamiltonian_matrix(Nnn, Nnn_prime, Nee, Nlocal, Nquadrature, Veff, Vh, &
        ele_pbc, ele_pbc_prime, dgr_fem, &
        S_prime, H_prime, IA_pbc, JA_pbc,rank)
        implicit none

        integer, intent(in) :: Nnn, Nnn_prime, Nee, Nlocal, Nquadrature
        integer, intent(in) :: ele_pbc(Nee,Nlocal), ele_pbc_prime(Nee,Nlocal)
        double precision, intent(in) :: Veff(Nee*Nquadrature),Vh(Nee*Nquadrature)
        character(len=*), intent(in) :: dgr_fem

        double precision, allocatable, intent(out) :: S_prime(:), H_prime(:)
        integer, allocatable, intent(out) :: IA_pbc(:), JA_pbc(:)
        integer,intent(in) :: rank

        integer :: i, ii, k, kk, l, m, n
        integer :: neigh_pbc_size, neigh_pbc_prime_size
        logical :: mtest

        ! ! ---- replace neighbor_list_type with your actual derived type ----
        ! type(neighbor_list_type), allocatable :: neigh_pbc(:), neigh_pbc_prime(:)
        ! type(neighbor_list_type), allocatable :: neigh_NnToNg_pbc(:)
        ! ! ---------------------------------------------------------------

        complex(kind(1.0d0)), allocatable :: NnToNg_pbc_complex(:)

        double precision, allocatable :: H_prime0(:), A_prime0(:), S_prime0(:)
        double precision, allocatable :: H_prime_h(:)

        integer, allocatable :: IA_pbc0(:), JA_pbc0(:)
        integer, allocatable :: IA0_pntrb(:), IA0_pntre(:)

        double precision, allocatable :: Alocal(:,:), A0local(:,:), A1local(:,:)
        double precision, allocatable :: location_temp(:)
        double precision, allocatable :: volume_pbc(:), volumegweight_pbc(:)

        ! -----------------------------------------------------------------
        ! The following are assumed to already exist in global/module scope:
        !
        ! dgr_fem, ZONE
        ! NnToNg_pbc
        ! gpoint, gweight
        ! p2_matrix, p3_matrix
        ! Vh
        ! Jdet, Jit
        !
        ! subroutines/functions:
        ! construct_NnToNg_pbc
        ! mass_mat
        ! jacobian
        ! basis_p2, basis_p2_del
        ! basis_p3, basis_p3_del
        !
        ! -----------------------------------------------------------------

        allocate(neigh_NnToNg_pbc(Nee*Nquadrature))
        call construct_NnToNg_pbc(Nee, Nquadrature, Nlocal)

        allocate(NnToNg_pbc_complex(size(NnToNg_pbc)))
        NnToNg_pbc_complex = NnToNg_pbc * ZONE

        allocate(neigh_pbc(Nnn))
        allocate(neigh_pbc_prime(Nnn_prime))

        do i = 1, Nee
        do m = 1, Nlocal
        do n = 1, Nlocal

        mtest = .true.
        if (neigh_pbc(ele_pbc(i,m))%find(ele_pbc(i,n))) mtest = .false.
        if (mtest) call neigh_pbc(ele_pbc(i,m))%insert(ele_pbc(i,n))

        mtest = .true.
        if (neigh_pbc_prime(ele_pbc_prime(i,m))%find(ele_pbc_prime(i,n))) mtest = .false.
        if (mtest) call neigh_pbc_prime(ele_pbc_prime(i,m))%insert(ele_pbc_prime(i,n))

        end do
        end do
        end do

        neigh_pbc_size = 0
        do i = 1, Nnn
        do ii = 1, neigh_pbc(i)%size
        neigh_pbc_size = neigh_pbc_size + 1
        end do
        end do

        if (rank==0) print *, 'nnz of unitcell -- ', neigh_pbc_size

        allocate(H_prime0(neigh_pbc_size))
        allocate(A_prime0(neigh_pbc_size))
        allocate(S_prime0(neigh_pbc_size))
        allocate(IA_pbc0(Nnn+1))
        allocate(JA_pbc0(neigh_pbc_size))

        ii = 0
        do i = 1, Nnn
        IA_pbc0(i) = ii + 1
        do l = 1, neigh_pbc(i)%size
        ii = ii + 1
        JA_pbc0(ii) = neigh_pbc(i)%get(l)
        end do
        end do
        IA_pbc0(Nnn+1) = neigh_pbc_size + 1

        allocate(IA0_pntrb(Nnn+1))
        allocate(IA0_pntre(Nnn+1))
        IA0_pntrb = IA_pbc0(1:Nnn)
        IA0_pntre = IA_pbc0(2:Nnn+1)

        neigh_pbc_prime_size = 0
        do i = 1, Nnn_prime
        do ii = 1, neigh_pbc_prime(i)%size
        neigh_pbc_prime_size = neigh_pbc_prime_size + 1
        end do
        end do

        if (rank==0) print *, 'nnz of unitcell with PBC -- ', neigh_pbc_prime_size

        allocate(H_prime(neigh_pbc_prime_size))
        allocate(H_prime_h(neigh_pbc_prime_size))
        allocate(S_prime(neigh_pbc_prime_size))
        allocate(IA_pbc(Nnn_prime+1))
        allocate(JA_pbc(neigh_pbc_prime_size))

        ii = 0
        do i = 1, Nnn_prime
        IA_pbc(i) = ii + 1
        do l = 1, neigh_pbc_prime(i)%size
        ii = ii + 1
        JA_pbc(ii) = neigh_pbc_prime(i)%get(l)
        end do
        end do
        IA_pbc(Nnn_prime+1) = neigh_pbc_prime_size + 1

        S_prime0 = 0.0d0
        S_prime  = 0.0d0

        if (rank==0) print *, 'assemble matrix using ', dgr_fem, ' polynomial basis function'

        call mass_mat
        

        if (dgr_fem == 'p2') then

        do i = 1, Nee
        call jacobian(ele_pbc(i,1), ele_pbc(i,2), ele_pbc(i,3), ele_pbc(i,4))
        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc0(ele_pbc(i,m)), IA_pbc0(ele_pbc(i,m)+1)-1
        if (JA_pbc0(kk) == ele_pbc(i,n)) k = kk
        end do
        if (k /= 0) then
        S_prime0(k) = S_prime0(k) + Jdet * p2_matrix(m,n)
        end if

        k = 0
        do kk = IA_pbc(ele_pbc_prime(i,m)), IA_pbc(ele_pbc_prime(i,m)+1)-1
        if (JA_pbc(kk) == ele_pbc_prime(i,n)) k = kk
        end do
        if (k /= 0) then
        S_prime(k) = S_prime(k) + Jdet * p2_matrix(m,n)
        end if
        end do
        end do
        end do

        allocate(Alocal(Nlocal,Nlocal))
        allocate(A0local(Nlocal,Nlocal))
        allocate(A1local(Nlocal,Nlocal))
        allocate(location_temp(3))

        H_prime   = 0.0d0
        H_prime_h = 0.0d0
        H_prime0  = 0.0d0
        A_prime0  = 0.0d0

        allocate(volume_pbc(Nee))
        allocate(volumegweight_pbc(Nee*Nquadrature))

        do i = 1, Nee

        call jacobian(ele_pbc(i,1), ele_pbc(i,2), ele_pbc(i,3), ele_pbc(i,4))

        volume_pbc(i) = Jdet / 6.0d0

        Alocal(:,:)  = 0.0d0
        A0local(:,:) = 0.0d0
        A1local(:,:) = 0.0d0

        do k = 1, Nquadrature
        call basis_p2_del(gpoint(k,:))
        call basis_p2(gpoint(k,:))
        do m = 1, Nlocal
        do n = 1, m
        A0local(m,n) = A0local(m,n) + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:))) * gweight(k)
        Alocal(m,n)  = Alocal(m,n)  + 0.5d0 * dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:))) * gweight(k)
        A1local(m,n) = A1local(m,n) + 0.5d0 * dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:))) * gweight(k)

        A1local(m,n) = A1local(m,n) + Vh((i-1)*Nquadrature+k) * phi_p2(m) * phi_p2(n) * gweight(k)
        Alocal(m,n)  = Alocal(m,n)  + Veff((i-1)*Nquadrature+k)      * phi_p2(m) * phi_p2(n) * gweight(k)
        end do
        end do
        volumegweight_pbc((i-1)*Nquadrature+k) = Jdet/6.0d0 * gweight(k)
        end do

        do m = 1, Nlocal
        do n = m+1, Nlocal
        Alocal(m,n)  = Alocal(n,m)
        A0local(m,n) = A0local(n,m)
        A1local(m,n) = A1local(n,m)
        end do
        end do

        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc(ele_pbc_prime(i,m)), IA_pbc(ele_pbc_prime(i,m)+1)-1
        if (JA_pbc(kk) == ele_pbc_prime(i,n)) k = kk
        end do
        if (k /= 0) then
        H_prime(k)   = H_prime(k)   + Alocal(m,n)  * Jdet / 6.0d0
        H_prime_h(k) = H_prime_h(k) + A1local(m,n) * Jdet / 6.0d0
        end if
        end do
        end do

        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc0(ele_pbc(i,m)), IA_pbc0(ele_pbc(i,m)+1)-1
        if (JA_pbc0(kk) == ele_pbc(i,n)) k = kk
        end do
        if (k /= 0) then
        H_prime0(k) = H_prime0(k) + Alocal(m,n)  * Jdet / 6.0d0
        A_prime0(k) = A_prime0(k) + A0local(m,n) * Jdet / 6.0d0
        end if
        end do
        end do
        end do

        else if (dgr_fem == 'p3') then

        do i = 1, Nee
        call jacobian(ele_pbc(i,1), ele_pbc(i,2), ele_pbc(i,3), ele_pbc(i,4))
        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc0(ele_pbc(i,m)), IA_pbc0(ele_pbc(i,m)+1)-1
        if (JA_pbc0(kk) == ele_pbc(i,n)) k = kk
        end do
        if (k /= 0) then
        S_prime0(k) = S_prime0(k) + Jdet * p3_matrix(m,n)
        end if

        k = 0
        do kk = IA_pbc(ele_pbc_prime(i,m)), IA_pbc(ele_pbc_prime(i,m)+1)-1
        if (JA_pbc(kk) == ele_pbc_prime(i,n)) k = kk
        end do
        if (k /= 0) then
        S_prime(k) = S_prime(k) + Jdet * p3_matrix(m,n)
        end if
        end do
        end do
        end do

        allocate(Alocal(Nlocal,Nlocal))
        allocate(A0local(Nlocal,Nlocal))
        allocate(A1local(Nlocal,Nlocal))
        allocate(location_temp(3))

        H_prime   = 0.0d0
        H_prime_h = 0.0d0
        H_prime0  = 0.0d0
        A_prime0  = 0.0d0

        allocate(volume_pbc(Nee))
        allocate(volumegweight_pbc(Nee*Nquadrature))

        do i = 1, Nee

        call jacobian(ele_pbc(i,1), ele_pbc(i,2), ele_pbc(i,3), ele_pbc(i,4))

        volume_pbc(i) = Jdet / 6.0d0

        Alocal(:,:)  = 0.0d0
        A0local(:,:) = 0.0d0
        A1local(:,:) = 0.0d0

        do k = 1, Nquadrature
        call basis_p3_del(gpoint(k,:))
        call basis_p3(gpoint(k,:))
        do m = 1, Nlocal
        do n = 1, m
        A0local(m,n) = A0local(m,n) + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:))) * gweight(k)
        Alocal(m,n)  = Alocal(m,n)  + 0.5d0 * dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:))) * gweight(k)
        A1local(m,n) = A1local(m,n) + 0.5d0 * dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:))) * gweight(k)

        A1local(m,n) = A1local(m,n) + Vh((i-1)*Nquadrature+k) * phi_p3(m) * phi_p3(n) * gweight(k)
        Alocal(m,n)  = Alocal(m,n)  + Veff((i-1)*Nquadrature+k)      * phi_p3(m) * phi_p3(n) * gweight(k)
        end do
        end do
        volumegweight_pbc((i-1)*Nquadrature+k) = Jdet/6.0d0 * gweight(k)
        end do

        do m = 1, Nlocal
        do n = m+1, Nlocal
        Alocal(m,n)  = Alocal(n,m)
        A1local(m,n) = A1local(n,m)
        A0local(m,n) = A0local(n,m)
        end do
        end do

        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc(ele_pbc_prime(i,m)), IA_pbc(ele_pbc_prime(i,m)+1)-1
        if (JA_pbc(kk) == ele_pbc_prime(i,n)) k = kk
        end do
        if (k /= 0) then
        H_prime(k)   = H_prime(k)   + Alocal(m,n)  * Jdet / 6.0d0
        H_prime_h(k) = H_prime_h(k) + A1local(m,n) * Jdet / 6.0d0
        end if
        end do
        end do

        do m = 1, Nlocal
        do n = 1, Nlocal
        k = 0
        do kk = IA_pbc0(ele_pbc(i,m)), IA_pbc0(ele_pbc(i,m)+1)-1
        if (JA_pbc0(kk) == ele_pbc(i,n)) k = kk
        end do
        if (k /= 0) then
        H_prime0(k) = H_prime0(k) + Alocal(m,n)  * Jdet / 6.0d0
        A_prime0(k) = A_prime0(k) + A0local(m,n) * Jdet / 6.0d0
        end if
        end do
        end do
        end do

        end if

    end subroutine assemble_Hamiltonian_matrix




    ! subroutine bands_compute(Nnn_prime,Nee,Nlocal,Nquadrature,kx,ky,kz,feast_M0,feast_Emin,feast_Emax,H_prime,S_prime,ele_pbc,ele_pbc_prime,dgr_fem,E_bands)



    !     !!!!!!!!!! FEAST
    !     character(len=1) :: UPLO='F' 
    !     integer, dimension(64) :: fpm
    !     double precision, dimension(:), allocatable :: res
    !     double precision :: epsout
    !     integer :: loop, info, M00
        

    !     S_prime_complex=S_prime*ZONE
        
    !     allocate(E(feast_M0), psi_complex(Nnn_prime,feast_M0), res(feast_M0))
    !     allocate(E_bands(M0,Nk))
    !     feast_M0
    !     feast_Emin=-70.0d0
    !     feast_Emax=0.0d0

    !     E_bands=0.0d0


    !     do k=1,Nk

    !         H_prime_complex=H_prime*ZONE

    !         if (dgr_fem=='p2') then

    !             do i=1,Nee
    !                 call jacobian(ele_pbc(i,1),ele_pbc(i,2),ele_pbc(i,3),ele_pbc(i,4))
    !                 do m=1,Nlocal
    !                     do n=1,Nlocal
    
    !                         ik=0.0d0
    !                         k2=0.0d0
    !                         do l=1,Nquadrature
                                
    !                             call basis_p2_del(gpoint(l,:))
    !                             call basis_p2(gpoint(l,:))
    !                             ik = ik + (dot_product((/kx(k),ky(k),kz(k)/),matmul(Jit,phi_p2_del(n,:)))*phi_p2(m)&
    !                                       -dot_product((/kx(k),ky(k),kz(k)/),matmul(Jit,phi_p2_del(m,:)))*phi_p2(n))*gweight(l)
    
    !                             k2 = k2 + (kx(k)**2+ky(k)**2+kz(k)**2)*phi_p2(m)*phi_p2(n)*gweight(l)
    
    
    !                         enddo
    
    !                         k2=0.5d0*k2*(Jdet)/6.0d0
    !                         ik=0.5d0*ik*(Jdet)/6.0d0
    
    
    !                         ii=0
    !                         do kk=IA_pbc(ele_pbc_prime(i,m)),IA_pbc(ele_pbc_prime(i,m)+1)-1
    !                             if (JA_pbc(kk)==ele_pbc_prime(i,n)) ii=kk
    !                         enddo
    !                         if (ii/=0) then

    !                                 H_prime_complex(ii)=H_prime_complex(ii)+cmplx(k2,ik,8)

    !                         end if
    
    !                     enddo
    !                 enddo
    !             enddo
    
    
    !         else if (dgr_fem=='p3') then
    
    !             do i=1,Nee
    !                 call jacobian(ele_pbc(i,1),ele_pbc(i,2),ele_pbc(i,3),ele_pbc(i,4))
    !                 do m=1,Nlocal
    !                     do n=1,Nlocal
    
    !                         ik=0.0d0
    !                         k2=0.0d0
    !                         do l=1,Nquadrature
                                
    !                             call basis_p3_del(gpoint(l,:))
    !                             call basis_p3(gpoint(l,:))
    !                             ik = ik + (dot_product((/kx(k),ky(k),kz(k)/),matmul(Jit,phi_p3_del(n,:)))*phi_p3(m)&
    !                                       -dot_product((/kx(k),ky(k),kz(k)/),matmul(Jit,phi_p3_del(m,:)))*phi_p3(n))*gweight(l)
    
    !                             k2 = k2 + (kx(k)**2+ky(k)**2+kz(k)**2)*phi_p3(m)*phi_p3(n)*gweight(l)
    
    
    !                         enddo
    
    !                         k2=0.5d0*k2*(Jdet)/6.0d0
    !                         ik=0.5d0*ik*(Jdet)/6.0d0
    
    
    !                         ii=0
    !                         do kk=IA_pbc(ele_pbc_prime(i,m)),IA_pbc(ele_pbc_prime(i,m)+1)-1
    !                             if (JA_pbc(kk)==ele_pbc_prime(i,n)) ii=kk
    !                         enddo
    !                         if (ii/=0) then

    !                                 H_prime_complex(ii)=H_prime_complex(ii)+cmplx(k2,ik,8)

    !                         end if
    
    !                     enddo
    !                 enddo
    !             enddo
    
    !         end if


    !         call feastinit(fpm)
    !         call zfeast_hcsrgv(UPLO,Nnn_prime,H_prime_complex,IA_pbc,JA_pbc,S_prime_complex,IA_pbc,JA_pbc,fpm,epsout,loop,feast_Emin,feast_Emax,feast_M0,E,psi_complex,M00,res,info)

    !         E_bands(1:M0,k)=E(1:M0)

    !         do i=1,M0!18
    !             print *,E_bands(i,k)
    !         enddo
    !         print *,'==========='


    !     enddo

    ! end subroutine bands_compute



    ! subroutine compute_bands(Nnn_prime, Nee, Nlocal, Nquadrature, Nk, kx, ky, kz, &
    !     feast_M0, feast_Emin, feast_Emax, &
    !     H_prime, S_prime, IA_pbc, JA_pbc, &
    !     ele_pbc, ele_pbc_prime, dgr_fem, E_bands, nL0)
    !     implicit none

    !     ! -----------------------------
    !     ! Inputs
    !     ! -----------------------------
    !     integer, intent(in) :: Nnn_prime, Nee, Nlocal, Nquadrature, Nk
    !     integer, intent(in) :: feast_M0
    !     double precision, intent(in) :: feast_Emin, feast_Emax
    !     double precision, intent(in) :: kx(:), ky(:), kz(:)
    !     double precision, intent(in) :: H_prime(:), S_prime(:)
    !     integer, intent(in) :: IA_pbc(:), JA_pbc(:)
    !     integer, intent(in) :: ele_pbc(Nee,Nlocal), ele_pbc_prime(Nee,Nlocal)
    !     character(len=*), intent(in) :: dgr_fem
    !     integer, intent(in) :: nL0

    !     ! -----------------------------
    !     ! Output
    !     ! -----------------------------
    !     double precision, allocatable, intent(out) :: E_bands(:,:)

    !     ! -----------------------------
    !     ! Local variables
    !     ! -----------------------------
    !     integer :: i, k, l, m, n, ii, kk
    !     integer :: loop, info, M00
    !     integer, dimension(64) :: fpm
    !     character(len=1) :: UPLO

    !     double precision :: epsout
    !     double precision :: ik, k2
    !     double precision :: phi_m, phi_n
    !     double precision :: grad_m(3), grad_n(3)
    !     double precision :: kval(3)

    !     double precision, allocatable :: E(:), res(:)
    !     complex(kind=kind(1.0d0)), allocatable :: H_prime_complex(:), S_prime_complex(:)
    !     complex(kind=kind(1.0d0)), allocatable :: psi_complex(:,:)

    !     ! Assumed global/module variables and routines:
    !     ! ZONE, gpoint, gweight, Jit, Jdet
    !     ! phi_p2, phi_p2_del, phi_p3, phi_p3_del
    !     ! jacobian, basis_p2, basis_p2_del, basis_p3, basis_p3_del
    !     ! feastinit, zfeast_hcsrgv

    !     !!!! MPI parameters 
    !     integer :: code,rank,nb_procs
    !     integer :: idk, key
    !     integer :: L12_COMM_WORLD,rank12,nb_procs12




    !     ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!1
    !     ! if (rank<=nb_procs/2-1) then
    !     !     color=1 ! first interval
    !     ! else
    !     !     color=2 ! second interval
    !     ! endif 
        
    !     ! !!!!!!!!!!!!!!!!! create new_mpi_comm_world
    !     ! key=0
    !     ! call MPI_COMM_SPLIT(MPI_COMM_WORLD,color,key,NEW_COMM_WORLD,code)
    !     ! call MPI_COMM_RANK(NEW_COMM_WORLD,lrank,code) ! local rank

    !     call MPI_COMM_SIZE(MPI_COMM_WORLD,nb_procs,code)
    !     call MPI_COMM_RANK(MPI_COMM_WORLD,rank,code)


    !     idk=rank+1-(rank/nL0)*nL0 ! which slice for particular rank

    !     !!!!!!! create L12_comm_world (local world for a given L1)
    !     key=rank!
    !     call MPI_COMM_SPLIT(MPI_COMM_WORLD,idk,key,L12_COMM_WORLD,code)

    !     call MPI_COMM_SIZE(L12_COMM_WORLD,nb_procs12,code)

    !     call MPI_COMM_RANK (L12_COMM_WORLD,rank12,code)

    !     print *, nb_procs,nb_procs12
    !     print *,'======='
    !     call MPI_BARRIER(MPI_COMM_WORLD ,code)
    !     print *,rank
    !     print *,'======='
    !     call MPI_BARRIER(MPI_COMM_WORLD ,code)
    !     print *,rank12
    !     print *,'======='
        
    !     ! stop



    !     UPLO = 'F'

    !     allocate(S_prime_complex(size(S_prime)))
    !     allocate(H_prime_complex(size(H_prime)))
    !     allocate(E(feast_M0), psi_complex(Nnn_prime, feast_M0), res(feast_M0))
    !     allocate(E_bands(feast_M0, Nk))

    !     S_prime_complex = S_prime * ZONE
    !     E_bands = 0.0d0

        

        

    !     do k = rank+1, Nk, nL0
    !     ! do k = 1, Nk

    !         kval = (/ kx(k), ky(k), kz(k) /)
    !         H_prime_complex = H_prime * ZONE

    !         do i = 1, Nee
    !             call jacobian(ele_pbc(i,1), ele_pbc(i,2), ele_pbc(i,3), ele_pbc(i,4))

    !             do m = 1, Nlocal
    !             do n = 1, Nlocal

    !                 ik = 0.0d0
    !                 k2 = 0.0d0

    !                 do l = 1, Nquadrature

    !                     if (dgr_fem == 'p2') then
    !                     call basis_p2_del(gpoint(l,:))
    !                     call basis_p2(gpoint(l,:))
    !                     grad_m = matmul(Jit, phi_p2_del(m,:))
    !                     grad_n = matmul(Jit, phi_p2_del(n,:))
    !                     phi_m = phi_p2(m)
    !                     phi_n = phi_p2(n)

    !                     else if (dgr_fem == 'p3') then
    !                     call basis_p3_del(gpoint(l,:))
    !                     call basis_p3(gpoint(l,:))
    !                     grad_m = matmul(Jit, phi_p3_del(m,:))
    !                     grad_n = matmul(Jit, phi_p3_del(n,:))
    !                     phi_m = phi_p3(m)
    !                     phi_n = phi_p3(n)

    !                     else
    !                     if (rank12==0) print *, 'Error in bands_compute: unsupported dgr_fem = ', trim(dgr_fem)
    !                     stop
    !                     end if

    !                     ik = ik + (dot_product(kval, grad_n) * phi_m - dot_product(kval, grad_m) * phi_n) * gweight(l)
    !                     k2 = k2 + dot_product(kval, kval) * phi_m * phi_n * gweight(l)

    !                 end do

    !                 k2 = 0.5d0 * k2 * Jdet / 6.0d0
    !                 ik = 0.5d0 * ik * Jdet / 6.0d0

    !                 ii = 0
    !                 do kk = IA_pbc(ele_pbc_prime(i,m)), IA_pbc(ele_pbc_prime(i,m)+1)-1
    !                     if (JA_pbc(kk) == ele_pbc_prime(i,n)) then
    !                     ii = kk
    !                     exit
    !                     end if
    !                 end do

    !                 if (ii /= 0) then
    !                 H_prime_complex(ii) = H_prime_complex(ii) + cmplx(k2, ik, kind=8)
    !                 end if

    !             end do
    !             end do
    !         end do

    !         ! call zsave_system_mtx(trim('dongming_feast_l2_test'),'N',H_prime_complex,IA_pbc,JA_pbc,S_prime_complex)

    !         ! stop

            

    !         ! call feastinit(fpm)
    !         call pfeastinit(fpm,L12_COMM_WORLD,1) ! last one is number of processors for L3

    !         ! fpm(1)=1!-idk !! print info the files feast1.log for contour1 and feast2.log for contour 2 

    !         ! fpm(1)=1
    !         fpm(3)=5

    !         call pzfeast_hcsrgv(UPLO, Nnn_prime, H_prime_complex, IA_pbc, JA_pbc, &
    !             S_prime_complex, IA_pbc, JA_pbc, &
    !             fpm, epsout, loop, feast_Emin, feast_Emax, &
    !             feast_M0, E, psi_complex, M00, res, info)

    !         ! if (info /= 0) then
    !         ! print *, 'Warning in bands_compute: FEAST returned info = ', info, ' at k-point ', k
    !         ! end if

    !         ! E_bands(:,k) = 0.0d0
    !         if (M00 > 0) E_bands(1:M00,k) = E(1:M00)

    !         do i=1,feast_M0!18
    !             if (rank12==0) print *,E_bands(i,k)
    !         enddo
    !         print *,'==========='

    !     end do

    !     call MPI_ALLREDUCE(MPI_IN_PLACE,E_bands,feast_M0*Nk,MPI_DOUBLE_PRECISION,MPI_SUM,L12_COMM_WORLD,code) 

    ! end subroutine compute_bands




    subroutine compute_bands(Nnn_prime, Nee, Nlocal, Nquadrature, Nk, kx, ky, kz, &
        feast_M0, feast_Emin, feast_Emax, &
        H_prime, S_prime, IA_pbc, JA_pbc, &
        ele_pbc, ele_pbc_prime, dgr_fem, E_bands, nL0, bands_output_filename)

        ! use mpi

        implicit none

        ! -----------------------------
        ! Inputs
        ! -----------------------------
        integer, intent(in) :: Nnn_prime, Nee, Nlocal, Nquadrature, Nk
        integer, intent(in) :: feast_M0
        double precision, intent(in) :: feast_Emin, feast_Emax
        double precision, intent(in) :: kx(:), ky(:), kz(:)
        double precision, intent(in) :: H_prime(:), S_prime(:)
        integer, intent(in) :: IA_pbc(:), JA_pbc(:)
        integer, intent(in) :: ele_pbc(Nee,Nlocal), ele_pbc_prime(Nee,Nlocal)
        character(len=*), intent(in) :: dgr_fem
        integer, intent(in) :: nL0
        character(len=*), intent(in) :: bands_output_filename

        ! -----------------------------
        ! Output
        ! -----------------------------
        double precision, allocatable, intent(out) :: E_bands(:,:)

        ! -----------------------------
        ! Local variables
        ! -----------------------------
        integer :: i, k, l, m, n, ii, kk
        integer :: loop, info, M00
        integer, dimension(64) :: fpm
        character(len=1) :: UPLO

        double precision :: epsout
        double precision :: ik, k2
        double precision :: phi_m, phi_n
        double precision :: grad_m(3), grad_n(3)
        double precision :: kval(3)

        double precision, allocatable :: E(:), res(:)
        complex(kind=kind(1.0d0)), allocatable :: H_prime_complex(:), S_prime_complex(:)
        complex(kind=kind(1.0d0)), allocatable :: psi_complex(:,:)

        ! Assumed global/module variables and routines:
        ! ZONE, gpoint, gweight, Jit, Jdet
        ! phi_p2, phi_p2_del, phi_p3, phi_p3_del
        ! jacobian, basis_p2, basis_p2_del, basis_p3, basis_p3_del
        ! feastinit, zfeast_hcsrgv

        !!!! MPI parameters 
        ! integer :: code,rank,nb_procs
        ! integer :: idk, key
        ! integer :: L12_COMM_WORLD,rank12,nb_procs12

        integer :: code, rank, nb_procs
        integer :: idk, key
        integer :: L12_COMM_WORLD, rank12, nb_procs12
        integer :: nL3
        integer :: output_unit, output_status
        integer, allocatable :: bands_per_k(:)

        call MPI_COMM_SIZE(MPI_COMM_WORLD, nb_procs, code)
        call MPI_COMM_RANK(MPI_COMM_WORLD, rank, code)

        ! nL0 is the number of independent k-point groups.
        ! There cannot be more nonempty groups than MPI ranks.
        if (nL0 < 1 .or. nL0 > nb_procs) then
            if (rank == 0) then
                write(*,*) 'ERROR: nL0 must satisfy 1 <= nL0 <= number of MPI ranks'
                write(*,*) 'nL0 = ', nL0, ', MPI ranks = ', nb_procs
            end if
            call MPI_ABORT(MPI_COMM_WORLD, 1, code)
        end if

        ! 1-based k-point group ID.
        idk = mod(rank, nL0) + 1

        ! Ranks with the same idk cooperate on the same k-points.
        key = rank
        call MPI_COMM_SPLIT(MPI_COMM_WORLD, idk, key, &
                            L12_COMM_WORLD, code)

        call MPI_COMM_SIZE(L12_COMM_WORLD, nb_procs12, code)
        call MPI_COMM_RANK(L12_COMM_WORLD, rank12, code)

        UPLO = 'F'

        allocate(S_prime_complex(size(S_prime)))
        allocate(H_prime_complex(size(H_prime)))
        allocate(E(feast_M0))
        allocate(psi_complex(Nnn_prime, feast_M0))
        allocate(res(feast_M0))
        allocate(E_bands(feast_M0, Nk))
        allocate(bands_per_k(Nk))

        S_prime_complex = cmplx(S_prime, 0.0d0, kind=kind(1.0d0))
        E_bands = 0.0d0
        bands_per_k = 0

        ! pfeastinit's third argument is an input/output argument.
        ! Do not pass the literal constant 1.
        nL3 = 1

        ! Initialize PFEAST only once for this communicator.
        call pfeastinit(fpm, L12_COMM_WORLD, nL3)

        ! FEAST convergence threshold is 10^(-fpm(3)).
        ! fpm(3)=5 means only approximately 1.0e-5.
        fpm(3) = 12

        ! Optional runtime output:
        ! if (rank12 == 0) fpm(1) = 1

        ! Every rank in a particular subgroup now visits the same k-points.
        do k = idk, Nk, nL0

            kval = (/ kx(k), ky(k), kz(k) /)

            H_prime_complex = cmplx(H_prime, 0.0d0, &
                                    kind=kind(1.0d0))

            ! -----------------------------------------------------------
            ! Assemble H(k). This is your existing assembly code.
            ! Every rank in L12_COMM_WORLD assembles the same k-point.
            ! -----------------------------------------------------------
            do i = 1, Nee

                call jacobian(ele_pbc(i,1), ele_pbc(i,2), &
                            ele_pbc(i,3), ele_pbc(i,4))

                do m = 1, Nlocal
                    do n = 1, Nlocal

                        ik = 0.0d0
                        k2 = 0.0d0

                        do l = 1, Nquadrature

                            if (dgr_fem == 'p2') then

                                call basis_p2_del(gpoint(l,:))
                                call basis_p2(gpoint(l,:))

                                grad_m = matmul(Jit, phi_p2_del(m,:))
                                grad_n = matmul(Jit, phi_p2_del(n,:))

                                phi_m = phi_p2(m)
                                phi_n = phi_p2(n)

                            else if (dgr_fem == 'p3') then

                                call basis_p3_del(gpoint(l,:))
                                call basis_p3(gpoint(l,:))

                                grad_m = matmul(Jit, phi_p3_del(m,:))
                                grad_n = matmul(Jit, phi_p3_del(n,:))

                                phi_m = phi_p3(m)
                                phi_n = phi_p3(n)

                            else

                                if (rank == 0) then
                                    write(*,*) 'Unsupported dgr_fem: ', &
                                            trim(dgr_fem)
                                end if

                                call MPI_ABORT(MPI_COMM_WORLD, 2, code)

                            end if

                            ik = ik +                                      &
                                (dot_product(kval, grad_n) * phi_m          &
                            - dot_product(kval, grad_m) * phi_n)         &
                            * gweight(l)

                            k2 = k2 + dot_product(kval, kval)               &
                                    * phi_m * phi_n * gweight(l)

                        end do

                        k2 = 0.5d0 * k2 * Jdet / 6.0d0
                        ik = 0.5d0 * ik * Jdet / 6.0d0

                        ii = 0

                        do kk = IA_pbc(ele_pbc_prime(i,m)),                &
                                IA_pbc(ele_pbc_prime(i,m)+1)-1

                            if (JA_pbc(kk) == ele_pbc_prime(i,n)) then
                                ii = kk
                                exit
                            end if

                        end do

                        if (ii /= 0) then
                            H_prime_complex(ii) = H_prime_complex(ii)      &
                                + cmplx(k2, ik, kind=kind(1.0d0))
                        end if

                    end do
                end do
            end do

            ! Initialize outputs so failed FEAST calls cannot leave stale data.
            E           = 0.0d0
            res         = 0.0d0
            psi_complex = cmplx(0.0d0, 0.0d0, kind=kind(1.0d0))
            M00         = 0
            info        = 0

            ! All ranks in L12_COMM_WORLD call this with the same H(k).
            call pzfeast_hcsrgv(UPLO, Nnn_prime,                       &
                H_prime_complex, IA_pbc, JA_pbc,                       &
                S_prime_complex, IA_pbc, JA_pbc,                       &
                fpm, epsout, loop, feast_Emin, feast_Emax,             &
                feast_M0, E, psi_complex, M00, res, info)

            if (info /= 0) then

                if (rank12 == 0) then
                    write(*,*) 'FEAST warning/error at k-point ', k,   &
                            ': info = ', info
                end if

            else

                ! Critical: only one process in the subgroup contributes.
                if (rank12 == 0 .and. M00 > 0) then
                    E_bands(1:M00, k) = E(1:M00)
                    bands_per_k(k) = M00
                end if

                if (rank12==0) print *,'k-points index',k

                do i=1,feast_M0!18
                    if (rank12==0) print *,E_bands(i,k)
                enddo

                if (rank12==0) print *,'==========='
                

            end if

            ! if (rank12 == 0) then
            !     write(*,'(A,I0,A,I0,A,I0)')                             &
            !         'Finished k-point ', k,                             &
            !         ' using group ', idk,                               &
            !         '; eigenvalues found = ', M00
            ! end if

            

        end do

        ! Each k-point column has exactly one nonzero contributor:
        ! the rank-0 process of the group responsible for that k-point.
        call MPI_ALLREDUCE(MPI_IN_PLACE, E_bands, feast_M0*Nk,          &
                        MPI_DOUBLE_PRECISION, MPI_SUM,               &
                        MPI_COMM_WORLD, code)

        call MPI_ALLREDUCE(MPI_IN_PLACE, bands_per_k, Nk, MPI_INTEGER, &
                        MPI_SUM, MPI_COMM_WORLD, code)

        if (rank == 0) then
            open(newunit=output_unit, file=trim(bands_output_filename), &
                status='replace', action='write', iostat=output_status)

            if (output_status /= 0) then
                write(*,'(A,1X,A)') 'ERROR: cannot open band output file:', &
                    trim(bands_output_filename)
                call MPI_ABORT(MPI_COMM_WORLD, 3, code)
            end if

            write(output_unit,'(A)') &
                '# k_index band_energy_1_hartree band_energy_2_hartree ...'

            do k = 1, Nk
                if (bands_per_k(k) > 0) then
                    write(output_unit,'(I0,*(1X,ES24.16))') k, &
                        (E_bands(i,k), i = 1, bands_per_k(k))
                else
                    write(output_unit,'(I0)') k
                end if
            end do

            close(output_unit)
            write(*,'(A,1X,A)') 'Wrote band data to', &
                trim(bands_output_filename)
        end if

        call MPI_COMM_FREE(L12_COMM_WORLD, code)

        

    end subroutine compute_bands







end module postprocessing_x