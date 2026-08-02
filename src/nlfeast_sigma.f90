module nlfeast_sigma

    use tools
    use basisfunctions
    use potentials
    use potentials_gw

    implicit none

    ! include 'mpif.h'

    contains




! subroutine zfeast_hrci_hartreefock(UPLO,N,sa,sb,isa,jsa,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)

!     character(len=1),intent(in) :: UPLO
!     integer,intent(in) :: N
!     integer,dimension(*),intent(in) :: isa
!     double precision,dimension(*),intent(in) :: sa,sb
!     integer,dimension(*),intent(in) :: jsa
!     integer,dimension(*),intent(inout) :: fpm
!     double precision,intent(in) :: epsout 
!     integer,intent(in) :: loop
!     double precision,intent(in) :: Emin,Emax
!     ! double precision,intent(in) :: r
!     integer,intent(in) :: M0
!     double precision,dimension(*),intent(inout)  :: E
!     double precision,dimension(N,*),intent(inout) :: X
!     integer,intent(inout) :: mode
!     double precision,dimension(*),intent(inout)  :: res
!     integer,intent(inout) :: info

!     !!! RCI
!     integer :: id,ijob,infoloc2,infoloc1,nfact
!     complex(kind=kind(1.0d0)) :: Ze
!     complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
!     complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
!     integer ,dimension(:,:),allocatable :: ipivloc
!     double precision,external :: zlange

!     complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz0,psaz0,saz1
!     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp0,sazh,saz1_temp
    
    
!     !!!!!!!! pardiso
!     integer(8),dimension(:,:),allocatable :: pt,pt2
!     integer,dimension(:,:),allocatable :: iparm,iparm2
!     integer(8),dimension(:),allocatable :: pt3
!     integer,dimension(:),allocatable :: iparm3
!     integer :: mtype
!     integer :: MAXFCT,MNUM,PHASE,MSGLVL
!     integer :: idum

!     !!!!!!! iterative solver
!     !!!! for bicgstab
!     logical :: comb,com
!     double precision, dimension(:),allocatable::nres,norm
!     integer :: linloops
!     double precision :: lintargeterror
!     integer(8)  :: fout
!     complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
!     integer :: ijob2,j1,j2,infoloc3
    
!     CHARACTER(len=:), dimension(:), allocatable :: matdescrb
!     CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

!     allocate(character(len=1) :: matdescra(6))
!     allocate(character(len=1) :: matdescrb(6))

!     matdescra=(/'G','X','X','F','X','X'/)
!     matdescrb=(/'S','L','N','F','X','X'/)



! end subroutine zfeast_hrci_hartreefock

subroutine zfeast_scsrnev_sigma(UPLO,N,N0,N1,sa,sb,isa,jsa,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
  !  Purpose 
  !  =======
  !  FEAST SPARSE INTERFACE
  !  Solve the (A0+(E*Bh-h)(E*B1-A1)^(-1)(E*Bh-h)^T)x0=(A0+Sigma(E))x0=E*B0x0 eigenvalue problem
  ! 
  !  The equation is derived from an original linear eigenvalue problem Ax=EBx 
  !  with     A = | A0   h  |  B = | B0   Bh |   x = |x0| 
  !               | h^T  A1 |      | Bh^T B1 |       |x1|
  ! 
  !  DOUBLE PRECISION version  
  ! 
  !  Arguments
  !  =========
  !  UPLO       (input)       character: specifies whether the full part, or the upper or lower
  !                           triangular part of the matrix(ces) is(are) being supplied.
  !  N          (input)        INTEGER: Size system
  !  N0         (input)        INTEGER: Size A0 system
  !  N1         (input)        INTEGER: Size A1 system
  !  sa         (input)        COMPLEX DOUBLE PRECISION (nnzmax,dmax+1):  Matrices A- CSR format with nnzmax=max of nnz (non-zero elements) among all A sparse matrices
  !  isa        (input)        INTEGER(N+1,dmax+1): CSR row array of Matrices A
  !  jsa        (input)        INTEGER(nnzmax,dmax+1): CSR column array of Matrices A
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!! LIST of FEAST ARGUMENTS COMMON TO ALL FEAST INTERFACES
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !  fpm (input/output) INTEGER(*) : FEAST parameters
  !  epsout     (output)       REAL DOUBLE PRECISION : Error on the trace
  !  loop       (output)       INTEGER : # of iterative loop to reach convergence 
  !  Emid       (input)        COMPLEX DOUBLE PRECISION: search interval
  !   r         (input/output) REAL DOUBLE PRECISION: horizontal radius of the search interval
  !                            comments: (input)  Emid,r dummy variables
  !                                      (output) Emid,r calculated/estimated from custom contour
  !                            expert comments: (input)  Emid,r provided by user if default contour i.e. fpm(29)=1
  !                                             (output) Emid,r unchanged if fpm(29)=1
  !  M0         (input/output) INTEGER: Size subspace
  !  E          (output)       COMPLEX DOUBLE PRECISION(M0)   : Eigenvalues -solution
  !  X          (input/output) COMPLEX DOUBLE PRECISION(N0,M0) : 
  !                                                       On entry: subspace initial guess if fpm(5)=1 
  !                                                       On exit : Eigenvectors-solution
  !  mode       (output)       INTEGER : # of eigenvalues found in the search interval
  !  res        (output)       REAL DOUBLE PRECISION(M0) : Relative Residual of the solution (1-norm)
  !                                                                                 
  !  info       (output)       INTEGER: Error handling (0: successful exit)
  !


    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,N0,N1
    integer,dimension(*),intent(in) :: isa
    double precision,dimension(*),intent(in) :: sa,sb
    integer,dimension(*),intent(in) :: jsa
    integer,dimension(*),intent(inout) :: fpm
    double precision,intent(in) :: epsout 
    integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
    complex(kind=kind(1.0d0)),dimension(N0,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(*),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k

    integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    integer :: nnz0,nnz1,nnzh

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz0,psaz0,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp0,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)




    !!!! build A0 and B0 from A and B !!!!
    nnz0=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)<=N0) nnz0=nnz0+1
        enddo
    enddo

    allocate(isa0(N0+1),jsa0(nnz0),sa0(nnz0),sb0(nnz0))
    isa0(1)=1
    k=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)<=N0) then
                k=k+1
                jsa0(k)=jsa(j)
                sa0(k)=sa(j)
                sb0(k)=sb(j)
            end if
        enddo
        isa0(i+1)=k+1
    enddo

    allocate(isa0_pntrb(N0),isa0_pntre(N0))
    isa0_pntrb(:)=isa0(1:N0)
    isa0_pntre(:)=isa0(2:N0+1)



    !!!! build A1 and B1 from A and B !!!!
    nnz1=0
    do i=N0+1,N0+N1
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) nnz1=nnz1+1
        enddo
    enddo

    allocate(isa1(N1+1),jsa1(nnz1),sa1(nnz1),sb1(nnz1))
    isa1(1)=1
    k=0
    do i=N0+1,N0+N1
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) then
                k=k+1
                jsa1(k)=jsa(j)-N0
                sa1(k)=sa(j)
                sb1(k)=sb(j)
            end if
        enddo
        isa1(i+1-N0)=k+1
    enddo



    !!!! build h and Bh from A and B !!!!
    nnzh=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) nnzh=nnzh+1
        enddo
    enddo

    allocate(isah(N0+1),jsah(nnzh),sah(nnzh),sbh(nnzh))
    isah(1)=1
    k=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) then
                k=k+1
                jsah(k)=jsa(j)-N0
                sah(k)=sa(j)
                sbh(k)=sb(j)
            end if
        enddo
        isah(i+1)=k+1
    enddo

    allocate(isah_pntrb(N0),isah_pntre(N0))
    isah_pntrb(:)=isah(1:N0)
    isah_pntre(:)=isah(2:N0+1)
    
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=12!32!16!128!64!16!32!16 ! number of contour points
    fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    fpm(42)=0 ! double (0) or single (1) precision

    fpm(45)=8!4!8!4 ! precision bicgstab
    fpm(46)=1000 ! number ofiterations

    fpm(4)=50



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N0,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N0,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N0,M0))
    allocate(zwork(N0,2*M0))
    
    
    allocate(zaux(N0,M0))


    allocate(saz0(nnz0,nfact))
    allocate(psaz0(nnz0,nfact))
    allocate(saztemp0(nnz0))

    allocate(work_temp0(N1,1))
    allocate(work_temp1(N1,1))
    allocate(work_temp2(N0,1))

    allocate(sazh(nnzh))
    allocate(saz1(nnz1,nfact))
    allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(N0,7*M0))
    allocate(bwork2(M0,4))   

    allocate(bwork0_temp(N0,M0))
    allocate(bwork1_temp(N1,M0))
    allocate(bwork2_temp(N1,M0))
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_srcinev(ijob,N0,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        select case(ijob)
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

    id=fpm(33) !! id of factorization (for fpm(10) flag) 

    saz0(:,id)=Ze*sb0-sa0
            
    !!!! Factorize

    PHASE=12 !include the symbolic factorization
    psaz0(:,id)=saz0(:,id) ! save preconditioner
    call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N0,psaz0(1,id),isa0,jsa0,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


    saz1(:,id)=Ze*sb1-sa1
    
    call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

    if (infoloc2/=0) then
        info=-2
    end if
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            id=fpm(33)

        !!!! direct solver 
        !PHASE=33 ! solve
        !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
        !!!! iterative bicgstab solver
            lintargeterror=10d0**(-fpm(45))
            linloops=fpm(46)
            nres=1.0d0 ! max rhs norm
            zaux(1:N0,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!! RCI bicgstab using ZeI-A as preconditoner
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
        ijob2=-1
        do while (ijob2/=0)
        call zbicgstab_rci(ijob2,N0,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

        select case(ijob2)
            case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

        !!!! direct solver 
            PHASE=33 ! solve
        IPARM(6,:)=0 ! solution and rhs are separated
        call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N0,psaz0(1,id),isa0,jsa0,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
        
        
        case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)


        call wzcsrmm('U','N',N0,N0,fpm(23),(1.0d0,0.0d0),saz0(1,id),isa0,jsa0,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))


        sazh(:)=Ze*sbh-sah

        call mkl_zcsrmm('T',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bwork1(1,j1),N0,(0.0d0,0.0d0),bwork1_temp(1,1),N1)
        

        PHASE=33

        IPARM2(6,:)=0 ! solution and rhs are separated
        call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

        call mkl_zcsrmm('N',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bwork2_temp(1,1),N1,(0.0d0,0.0d0),bwork0_temp(1,1),N0)


        bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)-bwork0_temp(:,:)

        
        end select
        end do
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


            
            
        call ZCOPY( N0*fpm(23), zaux, 1, zwork, 1 )

        fpm(60)=fpm(60)+linloops
        if (com) then
        write(fout,'(A)',advance='no') '  #it  '
        write(fout,'(I4)',advance='no') linloops
        write(fout,'(A)',advance='no') '; res min='
        write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
        write(fout,'(A)',advance='no') '; res max='
        write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
        write(fout,*)
        endif

        
        
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(33) !! compute norm at Ze  ||T(Ze)||
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!! Add the contribution of the energy to the matrix (Ae<=EI-A)

        saztemp0(:)=Ze*sb0-sa0

        Ze=0.0d0
        do i=1,N0
            do k=isa0(i),isa0(i+1)-1
                ! if (ujsa0(ii)==i) then
                    Ze=Ze+abs(saztemp0(k))**2
                ! else
                !     Ze=Ze+2*abs(saztemp(ii))**2
                ! end if
            enddo
        end do
        Ze=sqrt(Ze)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication
            
            !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)
            
            !!!!
            do i=1,fpm(23)

                print *,E(i),res(i)

                saztemp0(:)=E(i)*sb0-sa0

                call mkl_zcsrmm('N',N0,1,N0,(-1.0d0,0.0d0),matdescra,saztemp0,jsa0,isa0_pntrb,isa0_pntre,X(1,i),N0,(0.0d0,0.0d0),work(1,i),N0)

                sazh(:)=E(i)*sbh-sah

                call mkl_zcsrmm('T',N0,1,N1,(1.0d0,0.0d0),matdescra,sazh,jsah,isah_pntrb,isah_pntre,X(1,i),N0,(0.0d0,0.0d0),work_temp1(1,1),N1)

                saz1_temp(:)=E(i)*sb1-sa1

                PHASE=13

            IPARM3(6)=0 ! solution and rhs are separated
            call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp,isa1,jsa1,idum,1,IPARM3(1),MSGLVL,work_temp1(1,1),work_temp0(1,1),infoloc3)

            call mkl_zcsrmm('N',N0,1,N1,(1.0d0,0.0d0),matdescra,sazh,jsah,isah_pntrb,isah_pntre,work_temp0(1,1),N1,(0.0d0,0.0d0),work_temp2(1,1),N0)

            work(:,i)=work(:,i)+work_temp2(:,1)

    end do
    end select
    end do






    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    deallocate(isa0,jsa0,sa0,sb0)
    deallocate(isa0_pntrb,isa0_pntre)
    deallocate(isa1,jsa1,sa1,sb1)
    deallocate(isah,jsah,sah,sbh)
    deallocate(isah_pntrb,isah_pntre)




    !!!! FEAST
    deallocate(ipivloc)
    deallocate(zAq)
    deallocate(zBq)
    deallocate(work)
    deallocate(zwork)
    deallocate(zaux)
    deallocate(saz0)
    deallocate(psaz0)
    deallocate(saztemp0)
    deallocate(work_temp0)
    deallocate(work_temp1)
    deallocate(sazh)
    deallocate(saz1)
    deallocate(saz1_temp)
    deallocate(pt)
    deallocate(iparm)
    deallocate(pt2)
    deallocate(iparm2)
    deallocate(pt3)
    deallocate(iparm3)
    deallocate(nres)
    deallocate(bwork1)
    deallocate(bwork2)   
    deallocate(bwork1_temp)
    deallocate(bwork2_temp)




end subroutine zfeast_scsrnev_sigma









subroutine zfeast_synev_sigma(UPLO,N,N0,N1,A,lda,B,ldb,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)


    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,N0,N1
    double precision,dimension(N,N),intent(in) :: A,B
    integer,intent(in) :: lda,ldb
    integer,dimension(*),intent(inout) :: fpm
    double precision,intent(in) :: epsout 
    integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
    complex(kind=kind(1.0d0)),dimension(N0,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(*),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k

    double precision,dimension(:,:),allocatable :: A0,A1,h,ht,B0,B1,Bh,Bht
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: zNNtemp1,zNNtemp2,zNNtemp3,zNNtemp0
    integer,dimension(:),allocatable :: ipivloc2

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,dmax,nfact
    complex(kind=kind(1.0d0)) ,dimension(:,:),allocatable :: Aztemp
    complex(kind=kind(1.0d0)) ,dimension(:,:,:),allocatable :: Az
    complex ,dimension(:,:,:),allocatable :: Ac
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange



    !!!! build A0 and B0 from A and B !!!!
    allocate(A0(N0,N0),B0(N0,N0))
    A0(1:N0,1:N0)=A(1:N0,1:N0)
    B0(1:N0,1:N0)=B(1:N0,1:N0)

    !!!! build A1 and B1 from A and B !!!!
    allocate(A1(N1,N1),B1(N1,N1))
    A1(1:N1,1:N1)=A(N0+1:N0+N1,N0+1:N0+N1)
    B1(1:N1,1:N1)=B(N0+1:N0+N1,N0+1:N0+N1)

    !!!! build h and Bh from A and B !!!!
    allocate(h(N0,N1),Bh(N0,N1))
    h(1:N0,1:N1)=A(1:N0,N0+1:N0+N1)
    Bh(1:N0,1:N1)=B(1:N0,N0+1:N0+N1)

    !!!! build ht and Bht from A and B !!!!
    allocate(ht(N1,N0),Bht(N1,N0))
    ht(1:N1,1:N0)=A(N0+1:N0+N1,1:N0)
    Bht(1:N1,1:N0)=B(N0+1:N0+N1,1:N0)





    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=32!8 ! number of contour points
    fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    fpm(42)=0 ! double (0) or single (1) precision
    
    fpm(4)=50
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N0,nfact))


    !!!! mixed precision set-up (only double for now)
    allocate(Az(N0,N0,nfact))

    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N0,M0))
    allocate(Aztemp(N0,N0))  
    allocate(zwork(N0,2*M0))

    allocate(zNNtemp1(N1,N1))
    allocate(zNNtemp2(N1,N0))
    allocate(zNNtemp3(N0,N1))
    allocate(zNNtemp0(N0,N0))
    allocate(ipivloc2(N1))



    ijob=-1 ! initialization 
    do while (ijob/=0)

        call zfeast_srcinev(ijob,N0,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        
        select case(ijob)
        
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner if any-- 
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            ! print *,'================='
            ! print *,Ze
            ! print *,'================='

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            ! double precision

            Az(:,:,id)=Ze*B0-A0

            zNNtemp1=Ze*B1-A1
            zNNtemp2=Ze*Bht-ht
            zNNtemp3=Ze*Bh-h

            call ZSYTRF('U',N1,zNNtemp1,N1,ipivloc2,zNNtemp2,N1*N0,INFOloc2)
            call ZSYTRS('U',N1,N0,zNNtemp1,N1,ipivloc2,zNNtemp2,N1,INFOloc2)
            call ZGEMM('N','N',N0,N0,N1,(1.0d0,0.0d0),zNNtemp3,N0,zNNtemp2,N1,(0.0d0,0.0d0),zNNtemp0,N0)

            Az(:,:,id)=Az(:,:,id)-zNNtemp0

                
            !!!! Factorize
            call ZSYTRF(UPLO,N0,Az(1,1,id),N0,IPIVloc(1,id),zwork,N0*M0,INFOloc2)
                    
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)
            call ZSYTRS(UPLO,N0,fpm(23),Az(1,1,id),N0,IPIVloc(1,id),zwork,N0,INFOloc2)
                
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(33) !! compute norm at Ze  ||T(Ze)||
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   

            !!! Add the contribution of the energy to the matrix (Ae<=EI-A)

            Aztemp=Ze*B0-A0

            zNNtemp1=Ze*B1-A1
            zNNtemp2=Ze*Bht-ht
            zNNtemp3=Ze*Bh-h

            call ZSYTRF('U',N1,zNNtemp1,N1,ipivloc2,zNNtemp2,N1*N0,INFOloc2)
            call ZSYTRS('U',N1,N0,zNNtemp1,N1,ipivloc2,zNNtemp2,N1,INFOloc2)
            call ZGEMM('N','N',N0,N0,N1,(1.0d0,0.0d0),zNNtemp3,N0,zNNtemp2,N1,(0.0d0,0.0d0),zNNtemp0,N0)

            Aztemp=Aztemp-zNNtemp0

            Ze=ZLANGE('F',N0,N0,Aztemp,N0,zwork) !zwork is not used for Frobenius norm


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication
                
        !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)
                    
            !!!!
            do i=1,fpm(23)

                !!! Add the contribution of the energy to the matrix (Ae<=EI-A)
                Aztemp=E(i)*B0-A0

                zNNtemp1=E(i)*B1-A1
                zNNtemp2=E(i)*Bht-ht
                zNNtemp3=E(i)*Bh-h

                call ZSYTRF('U',N1,zNNtemp1,N1,ipivloc2,zNNtemp2,N1*N0,INFOloc2)
                call ZSYTRS('U',N1,N0,zNNtemp1,N1,ipivloc2,zNNtemp2,N1,INFOloc2)
                call ZGEMM('N','N',N0,N0,N1,(1.0d0,0.0d0),zNNtemp3,N0,zNNtemp2,N1,(0.0d0,0.0d0),zNNtemp0,N0)

                Aztemp=Aztemp-zNNtemp0
                
                call ZSYMM ('L',UPLO,N0,1,(-1.0d0,0.0d0),Aztemp(1,1),N0,X(1,i),N0,(0.0d0,0.0d0),work(1,i),N0)

            end do

        end select
    end do






end subroutine zfeast_synev_sigma





subroutine zfeast_scsrnev_sigma_pbc0(UPLO,N,N0,N1,Nnn,Nnn_prime,sa,sb,isa,jsa,sb2,isa2,jsa2,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
    !  Purpose 
    !  =======
    !  FEAST SPARSE INTERFACE
    !  Solve the (A0+(E*Bh-h)(E*B1-A1)^(-1)(E*Bh-h)^T)x0=(A0+Sigma(E))x0=E*B0x0 eigenvalue problem
    ! 
    !  The equation is derived from an original linear eigenvalue problem Ax=EBx 
    !  with     A = | A0   h  |  B = | B0   Bh |   x = |x0| 
    !               | h^T  A1 |      | Bh^T B1 |       |x1|
    ! 
    !  DOUBLE PRECISION version  
    ! 
    !  Arguments
    !  =========
    !  UPLO       (input)       character: specifies whether the full part, or the upper or lower
    !                           triangular part of the matrix(ces) is(are) being supplied.
    !  N          (input)        INTEGER: Size system
    !  N0         (input)        INTEGER: Size A1 system
    !  N1         (input)        INTEGER: Size A2 system
    !  sa         (input)        COMPLEX DOUBLE PRECISION (nnzmax,dmax+1):  Matrices A- CSR format with nnzmax=max of nnz (non-zero elements) among all A sparse matrices
    !  isa        (input)        INTEGER(N+1,dmax+1): CSR row array of Matrices A
    !  jsa        (input)        INTEGER(nnzmax,dmax+1): CSR column array of Matrices A
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! LIST of FEAST ARGUMENTS COMMON TO ALL FEAST INTERFACES
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !  fpm (input/output) INTEGER(*) : FEAST parameters
    !  epsout     (output)       REAL DOUBLE PRECISION : Error on the trace
    !  loop       (output)       INTEGER : # of iterative loop to reach convergence 
    !  Emid  (input)        COMPLEX DOUBLE PRECISION: search interval
    !   r          (input/output) REAL DOUBLE PRECISION: horizontal radius of the search interval
    !                            comments: (input)  Emid,r dummy variables
    !                                      (output) Emid,r calculated/estimated from custom contour
    !                            expert comments: (input)  Emid,r provided by user if default contour i.e. fpm(29)=1
    !                                             (output) Emid,r unchanged if fpm(29)=1
    !  M0         (input/output) INTEGER: Size subspace
    !  E          (output)       COMPLEX DOUBLE PRECISION(M0)   : Eigenvalues -solution
    !  X          (input/output) COMPLEX DOUBLE PRECISION(N0,M0) : 
    !                                                       On entry: subspace initial guess if fpm(5)=1 
    !                                                       On exit : Eigenvectors-solution
    !  mode       (output)       INTEGER : # of eigenvalues found in the search interval
    !  res        (output)       REAL DOUBLE PRECISION(M0) : Relative Residual of the solution (1-norm)
    !                                                                                 
    !  info       (output)       INTEGER: Error handling (0: successful exit)
    !
  
  
    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,N0,N1,Nnn,Nnn_prime
    integer,dimension(*),intent(in) :: isa,isa2
    double precision,dimension(*),intent(in) :: sa,sb,sb2
    integer,dimension(*),intent(in) :: jsa,jsa2
    integer,dimension(*),intent(inout) :: fpm
    double precision,intent(in) :: epsout 
    integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
    complex(kind=kind(1.0d0)),dimension(N0,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(*),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii

    integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    integer :: nnz0,nnz1,nnzh

    integer,dimension(:),allocatable :: isa0_pbc,jsa0_pbc,isa0_pbc_pntrb,isa0_pbc_pntre
    double precision,dimension(:), allocatable :: sa0_pbc,sb0_pbc
    integer :: nnz0_pbc
    
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: zsa0_pbc

    double precision,dimension(:,:), allocatable :: h1,h2,sh1,sh2
    complex(kind=kind(1.0d0)),dimension(:,:), allocatable :: t1,t2,t3,R1,R2,R3

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze,Ze_prime
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz0,psaz0,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp0,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)

    
    !!!! build A0 and B0 from A and B !!!!
    nnz0=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)<=N0) nnz0=nnz0+1
        enddo
    enddo

    allocate(isa0(N0+1),jsa0(nnz0),sa0(nnz0),sb0(nnz0))
    isa0(1)=1
    k=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)<=N0) then
                k=k+1
                jsa0(k)=jsa(j)
                sa0(k)=sa(j)
                sb0(k)=sb(j)
            end if
        enddo
        isa0(i+1)=k+1
    enddo

    allocate(isa0_pntrb(N0),isa0_pntre(N0))
    isa0_pntrb(:)=isa0(1:N0)
    isa0_pntre(:)=isa0(2:N0+1)


    do i=Nnn_prime+1,Nnn
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=Nnn_prime) then
                do k=isa0(i-Nnn_prime),isa0(i-Nnn_prime+1)-1
                    if (jsa0(k)==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            else if ((jsa0(j)>Nnn_prime).and.(jsa0(j)<=Nnn)) then
                do k=isa0(i-Nnn_prime),isa0(i-Nnn_prime+1)-1
                    if (jsa0(k)+Nnn_prime==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            end if
        enddo
    enddo

    do i=1,Nnn_prime
        do j=isa0(i),isa0(i+1)-1
            if ((jsa0(j)>Nnn_prime).and.(jsa0(j)<=Nnn)) then
                do k=isa0(i),isa0(i+1)-1
                    if (jsa0(k)+Nnn_prime==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            end if
        enddo
    enddo



    nnz0_pbc=0
    do i=1,Nnn_prime
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=Nnn_prime) nnz0_pbc=nnz0_pbc+1
        enddo
    enddo

    allocate(isa0_pbc(Nnn_prime+1),jsa0_pbc(nnz0_pbc),sa0_pbc(nnz0_pbc),sb0_pbc(nnz0_pbc))
    isa0_pbc(1)=1
    k=0
    do i=1,Nnn_prime
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=Nnn_prime) then
                k=k+1
                jsa0_pbc(k)=jsa0(j)
                sa0_pbc(k)=sa0(j)
                sb0_pbc(k)=sb0(j)
            end if
        enddo
        isa0_pbc(i+1)=k+1
    enddo


    allocate(isa0_pbc_pntrb(Nnn_prime),isa0_pbc_pntre(Nnn_prime))
    isa0_pbc_pntrb(:)=isa0_pbc(1:Nnn_prime)
    isa0_pbc_pntre(:)=isa0_pbc(2:Nnn_prime+1)

    allocate(zsa0_pbc(nnz0_pbc))

    do i=1,Nnn_prime
        do j=isa0_pbc(i),isa0_pbc(i+1)-1
            sb0_pbc(j)=sb2(j)
        enddo
    enddo










    nnz1=0
    do i=N0+1,N0+N1
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) nnz1=nnz1+1
        enddo
    enddo

    allocate(isa1(N1+1),jsa1(nnz1),sa1(nnz1),sb1(nnz1))
    isa1(1)=1
    k=0
    do i=N0+1,N0+N1
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) then
                k=k+1
                jsa1(k)=jsa(j)-N0
                sa1(k)=sa(j)
                sb1(k)=sb(j)
            end if
        enddo
        isa1(i+1-N0)=k+1
    enddo


    nnzh=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) nnzh=nnzh+1
        enddo
    enddo

    allocate(isah(N0+1),jsah(nnzh),sah(nnzh),sbh(nnzh))
    isah(1)=1
    k=0
    do i=1,N0
        do j=isa(i),isa(i+1)-1
            if (jsa(j)>N0) then
                k=k+1
                jsah(k)=jsa(j)-N0
                sah(k)=sa(j)
                sbh(k)=sb(j)
            end if
        enddo
        isah(i+1)=k+1
    enddo

    allocate(isah_pntrb(N0),isah_pntre(N0))
    isah_pntrb(:)=isah(1:N0)
    isah_pntre(:)=isah(2:N0+1)


    allocate(h1(Nnn-Nnn_prime,N1),sh1(Nnn-Nnn_prime,N1))
    allocate(h2(Nnn-Nnn_prime,N1),sh2(Nnn-Nnn_prime,N1))
    h1=0.0d0
    sh1=0.0d0
    do i=1,Nnn-Nnn_prime
        do j=isah(i),isah(i+1)-1
            h1(i,jsah(j))=sah(j)
            sh1(i,jsah(j))=sbh(j)
        enddo
    enddo
    h2=0.0d0
    sh2=0.0d0
    do i=Nnn_prime+1,Nnn
        do j=isah(i),isah(i+1)-1
            h2(i-Nnn_prime,jsah(j))=sah(j)
            sh2(i-Nnn_prime,jsah(j))=sbh(j)
        enddo
    enddo


    
    allocate(t1(Nnn-Nnn_prime,N1))
    allocate(t2(N1,Nnn-Nnn_prime))
    allocate(t3(N1,Nnn-Nnn_prime))
    allocate(R1(Nnn-Nnn_prime,Nnn-Nnn_prime),R2(Nnn-Nnn_prime,Nnn-Nnn_prime),R3(Nnn-Nnn_prime,Nnn-Nnn_prime))
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=32!16!128!64!16!32!16 ! number of contour points
    fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    fpm(42)=0 ! double (0) or single (1) precision

    fpm(45)=4 ! precision bicgstab
    fpm(46)=1000 ! number ofiterations

    fpm(4)=50



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N0,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(Nnn_prime,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(Nnn_prime,M0))
    allocate(zwork(Nnn_prime,2*M0))
    
    
    allocate(zaux(Nnn_prime,M0))


    allocate(saz0(nnz0_pbc,nfact))
    allocate(psaz0(nnz0_pbc,nfact))
    allocate(saztemp0(nnz0_pbc))

    allocate(work_temp0(N1,1))
    allocate(work_temp1(N1,1))
    allocate(work_temp2(N0,1))

    allocate(sazh(nnzh))
    allocate(saz1(nnz1,nfact))
    allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    ! com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(Nnn_prime,7*M0))
    allocate(bwork2(M0,4))   

    allocate(bwork0_temp(N0,M0))
    allocate(bwork1_temp(N1,M0))
    allocate(bwork2_temp(N1,M0))
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_srcinev(ijob,Nnn_prime,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        select case(ijob)
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

    id=fpm(33) !! id of factorization (for fpm(10) flag) 


    saz1(:,id)=Ze*sb1-sa1
    t2=transpose(Ze*sh1-h1)
    PHASE=13
    IPARM2(6,:)=0
    call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM2(1,id),MSGLVL,t2,t3,infoloc3)
    t1=Ze*sh1-h1
    call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R1,Nnn-Nnn_prime)
    t1=Ze*sh2-h2
    call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R2,Nnn-Nnn_prime)


    saz1(:,id)=Ze*sb1-sa1
    t2=transpose(Ze*sh2-h2)
    PHASE=13
    IPARM2(6,:)=0
    call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM2(1,id),MSGLVL,t2,t3,infoloc3)
    t1=Ze*sh2-h2
    call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R3,Nnn-Nnn_prime)
    

    ! Ze_prime = (-9.86664479390059d0,0.0d0)

    ! saz1(:,id)=Ze_prime*sb1-sa1
    ! t2=transpose(Ze_prime*sh1-h1)
    ! PHASE=13
    ! IPARM2(6,:)=0
    ! call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM2(1,id),MSGLVL,t2,t3,infoloc3)
    ! t1=Ze_prime*sh1-h1
    ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R1,Nnn-Nnn_prime)
    ! t1=Ze_prime*sh2-h2
    ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R2,Nnn-Nnn_prime)


    ! saz1(:,id)=Ze_prime*sb1-sa1
    ! t2=transpose(Ze_prime*sh2-h2)
    ! PHASE=13
    ! IPARM2(6,:)=0
    ! call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM2(1,id),MSGLVL,t2,t3,infoloc3)
    ! t1=Ze_prime*sh2-h2
    ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R3,Nnn-Nnn_prime)



    

    zsa0_pbc=(0.0d0,0.0d0)
    do i=1,Nnn-Nnn_prime
        do j=isa0_pbc(i),isa0_pbc(i+1)-1
            if (jsa0_pbc(j)<=Nnn-Nnn_prime) then
                zsa0_pbc(j)=sa0_pbc(j)*(1.0d0,0.0d0)+R1(i,jsa0_pbc(j))+R2(i,jsa0_pbc(j))+R2(jsa0_pbc(j),i)+R3(i,jsa0_pbc(j))  !!! +R1+R2+transpose(R2)+R3
            end if
        enddo
    enddo

    saz0(:,id)=Ze*sb0_pbc-zsa0_pbc
    ! saz0(:,id)=Ze*sb0_pbc-sa0_pbc
            
    !!!! Factorize

    PHASE=12 !include the symbolic factorization
    psaz0(:,id)=saz0(:,id) ! save preconditioner
    call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,Nnn_prime,psaz0(1,id),isa0_pbc,jsa0_pbc,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


    

    if (infoloc2/=0) then
        info=-2
    end if
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            id=fpm(33)

        !!!! direct solver 
        !PHASE=33 ! solve
        !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
        !!!! iterative bicgstab solver
            lintargeterror=10d0**(-fpm(45))
            linloops=fpm(46)
            nres=1.0d0 ! max rhs norm
            zaux(1:Nnn_prime,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!! RCI bicgstab using ZeI-A as preconditoner
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
        ijob2=-1
        do while (ijob2/=0)
        call zbicgstab_rci(ijob2,Nnn_prime,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

        select case(ijob2)
            case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

        !!!! direct solver 
            PHASE=33 ! solve
        IPARM(6,:)=0 ! solution and rhs are separated
        call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,Nnn_prime,psaz0(1,id),isa0_pbc,jsa0_pbc,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
        
        
        case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)


        call wzcsrmm('U','N',Nnn_prime,Nnn_prime,fpm(23),(1.0d0,0.0d0),saz0(1,id),isa0_pbc,jsa0_pbc,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))


        ! sazh(:)=Ze*sbh-sah

        ! call mkl_zcsrmm('T',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bwork1(1,j1),N0,(0.0d0,0.0d0),bwork1_temp(1,1),N1)
        

        ! PHASE=33

        ! IPARM2(6,:)=0 ! solution and rhs are separated
        ! call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

        ! call mkl_zcsrmm('N',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bwork2_temp(1,1),N1,(0.0d0,0.0d0),bwork0_temp(1,1),N0)


        ! bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)-bwork0_temp(:,:)

        
        end select
        end do
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


            
            
        call ZCOPY( Nnn_prime*fpm(23), zaux, 1, zwork, 1 )

        fpm(60)=fpm(60)+linloops
        if (com) then
        write(fout,'(A)',advance='no') '  #it  '
        write(fout,'(I4)',advance='no') linloops
        write(fout,'(A)',advance='no') '; res min='
        write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
        write(fout,'(A)',advance='no') '; res max='
        write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
        write(fout,*)
        endif

        
        
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(33) !! compute norm at Ze  ||T(Ze)||
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!! Add the contribution of the energy to the matrix (Ae<=EI-A)

        saztemp0(:)=Ze*sb0_pbc-sa0_pbc

        Ze=0.0d0
        do i=1,Nnn_prime
            do k=isa0_pbc(i),isa0_pbc(i+1)-1
                ! if (ujsa0(ii)==i) then
                    Ze=Ze+abs(saztemp0(k))**2
                ! else
                !     Ze=Ze+2*abs(saztemp(ii))**2
                ! end if
            enddo
        end do
        Ze=sqrt(Ze)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication
            
            !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)
            
            !!!!
            do i=1,fpm(23)

                print *,i,fpm(23),E(i)


                saz1_temp(:)=E(i)*sb1-sa1
                t2=transpose(E(i)*sh1-h1)
                PHASE=13
                IPARM3(6)=0
                call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp(1),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM3(1),MSGLVL,t2,t3,infoloc3)
                t1=E(i)*sh1-h1
                call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R1,Nnn-Nnn_prime)
                t1=E(i)*sh2-h2
                call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R2,Nnn-Nnn_prime)


                saz1_temp(:)=E(i)*sb1-sa1
                t2=transpose(E(i)*sh2-h2)
                PHASE=13
                IPARM3(6)=0
                call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp(1),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM3(1),MSGLVL,t2,t3,infoloc3)
                t1=E(i)*sh2-h2
                call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R3,Nnn-Nnn_prime)



                ! Ze_prime = (-9.86664479390059d0,0.0d0)

                ! saz1_temp(:)=Ze_prime*sb1-sa1
                ! t2=transpose(Ze_prime*sh1-h1)
                ! PHASE=13
                ! IPARM3(6)=0
                ! call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp(1),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM3(1),MSGLVL,t2,t3,infoloc3)
                ! t1=Ze_prime*sh1-h1
                ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R1,Nnn-Nnn_prime)
                ! t1=Ze_prime*sh2-h2
                ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R2,Nnn-Nnn_prime)


                ! saz1_temp(:)=Ze_prime*sb1-sa1
                ! t2=transpose(Ze_prime*sh2-h2)
                ! PHASE=13
                ! IPARM3(6)=0
                ! call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp(1),isa1,jsa1,idum,Nnn-Nnn_prime,IPARM3(1),MSGLVL,t2,t3,infoloc3)
                ! t1=Ze_prime*sh2-h2
                ! call ZGEMM('N','N',Nnn-Nnn_prime,Nnn-Nnn_prime,N1,(1.0d0,0.0d0),t1,Nnn-Nnn_prime,t3,N1,(0.0d0,0.0d0),R3,Nnn-Nnn_prime)




                zsa0_pbc=(0.0d0,0.0d0)
                do ii=1,Nnn-Nnn_prime
                    do j=isa0_pbc(ii),isa0_pbc(ii+1)-1
                        if (jsa0_pbc(j)<=Nnn-Nnn_prime) then
                            zsa0_pbc(j)=sa0_pbc(j)*(1.0d0,0.0d0)+R1(ii,jsa0_pbc(j))+R2(ii,jsa0_pbc(j))+R2(jsa0_pbc(j),ii)+R3(ii,jsa0_pbc(j))
                        end if
                    enddo
                enddo

                saztemp0(:)=E(i)*sb0_pbc-zsa0_pbc

                call mkl_zcsrmm('N',Nnn_prime,1,Nnn_prime,(-1.0d0,0.0d0),matdescra,saztemp0,jsa0_pbc,isa0_pbc(1),isa0_pbc(2),X(1,i),Nnn_prime,(0.0d0,0.0d0),work(1,i),Nnn_prime)


            end do
    end select
    end do






    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    deallocate(isa0,jsa0,sa0,sb0)
    deallocate(isa0_pntrb,isa0_pntre)
    deallocate(isa1,jsa1,sa1,sb1)
    deallocate(isah,jsah,sah,sbh)
    deallocate(isah_pntrb,isah_pntre)




    !!!! FEAST
    deallocate(ipivloc)
    deallocate(zAq)
    deallocate(zBq)
    deallocate(work)
    deallocate(zwork)
    deallocate(zaux)
    deallocate(saz0)
    deallocate(psaz0)
    deallocate(saztemp0)
    deallocate(work_temp0)
    deallocate(work_temp1)
    deallocate(sazh)
    deallocate(saz1)
    deallocate(saz1_temp)
    deallocate(pt)
    deallocate(iparm)
    deallocate(pt2)
    deallocate(iparm2)
    deallocate(pt3)
    deallocate(iparm3)
    deallocate(nres)
    deallocate(bwork1)
    deallocate(bwork2)   
    deallocate(bwork1_temp)
    deallocate(bwork2_temp)
  
  
  
  
  end subroutine zfeast_scsrnev_sigma_pbc0

subroutine zfeast_scsrnev_sigma_pbc(UPLO,N,N0,N1,N0_prime,sa,sb,isa,jsa,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info,sb2,isa2,jsa2)
    !  Purpose 
    !  =======
    !  FEAST SPARSE INTERFACE
    !  Solve the following eigenvalue problem
    !
    !  (A0+Sigma(E))x0=E*B0x0   --  where Sigma(E)=(E*Bh-h)(E*B1-A1)^(-1)(E*Bh-h)^T
    !
    !  using Periodic Boundary Condition(PBC)
    ! 
    !  The equation is derived from an original linear eigenvalue problem Ax=EBx 
    !  with     A = | A0   h  |  B = | B0   Bh |   x = |x0| 
    !               | h^T  A1 |      | Bh^T B1 |       |x1|
    ! 
    !  DOUBLE PRECISION version  
    ! 
    !  Arguments
    !  =========
    !  UPLO       (input)       character: specifies whether the full part, or the upper or lower
    !                           triangular part of the matrix(ces) is(are) being supplied.
    !  N          (input)        INTEGER: Size of system
    !  N0         (input)        INTEGER: Size of A0 system
    !  N1         (input)        INTEGER: Size of A1 system
    !  N0_prime   (input)        INTEGER: Size of A0_periodic system
    !  sa         (input)        COMPLEX DOUBLE PRECISION (nnzmax,dmax+1):  Matrices A- CSR format with nnzmax=max of nnz (non-zero elements) among all A sparse matrices
    !  isa        (input)        INTEGER(N+1,dmax+1): CSR row array of Matrices A
    !  jsa        (input)        INTEGER(nnzmax,dmax+1): CSR column array of Matrices A
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!! LIST of FEAST ARGUMENTS COMMON TO ALL FEAST INTERFACES
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !  fpm (input/output) INTEGER(*) : FEAST parameters
    !  epsout     (output)       REAL DOUBLE PRECISION : Error on the trace
    !  loop       (output)       INTEGER : # of iterative loop to reach convergence 
    !  Emid       (input)        COMPLEX DOUBLE PRECISION: search interval
    !   r         (input/output) REAL DOUBLE PRECISION: horizontal radius of the search interval
    !                            comments: (input)  Emid,r dummy variables
    !                                      (output) Emid,r calculated/estimated from custom contour
    !                            expert comments: (input)  Emid,r provided by user if default contour i.e. fpm(29)=1
    !                                             (output) Emid,r unchanged if fpm(29)=1
    !  M0         (input/output) INTEGER: Size subspace
    !  E          (output)       COMPLEX DOUBLE PRECISION(M0)   : Eigenvalues -solution
    !  X          (input/output) COMPLEX DOUBLE PRECISION(N0,M0) : 
    !                                                       On entry: subspace initial guess if fpm(5)=1 
    !                                                       On exit : Eigenvectors-solution
    !  mode       (output)       INTEGER : # of eigenvalues found in the search interval
    !  res        (output)       REAL DOUBLE PRECISION(M0) : Relative Residual of the solution (1-norm)
    !                                                                                 
    !  info       (output)       INTEGER: Error handling (0: successful exit)
    !
  
  
      character(len=1),intent(in) :: UPLO
      integer,intent(in) :: N,N0,N1,N0_prime
      double precision,dimension(*),intent(in) :: sa,sb,sb2
      integer,dimension(*),intent(in) :: isa,isa2
      integer,dimension(*),intent(in) :: jsa,jsa2
      integer,dimension(*),intent(inout) :: fpm
      double precision,intent(in) :: epsout 
      integer,intent(in) :: loop
      complex(kind=(kind(1.0d0))),intent(in) :: Emid
      double precision,intent(in) :: r
      integer,intent(in) :: M0
      complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
      complex(kind=kind(1.0d0)),dimension(N0_prime,*),intent(inout) :: X
      integer,intent(inout) :: mode
      double precision,dimension(*),intent(inout)  :: res
      integer,intent(inout) :: info
  
  
      integer :: i,j,k
  
      integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
      double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
      integer :: nnz0,nnz1,nnzh

      integer,dimension(:),allocatable :: isa0_pbc,jsa0_pbc,isa0_pbc_pntrb,isa0_pbc_pntre
      double precision,dimension(:), allocatable :: sa0_pbc,sb0_pbc
      integer :: nnz0_pbc

      integer,dimension(:),allocatable :: isp,jsp
      complex(kind=kind(1.0d0)),dimension(:), allocatable :: sp

  
      !!! RCI
      integer :: id,ijob,infoloc2,infoloc1,nfact
      complex(kind=kind(1.0d0)) :: Ze
      complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
      complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: workp1_temp,workp2_temp
      complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zaux
      integer ,dimension(:,:),allocatable :: ipivloc
      double precision,external :: zlange
  
      complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz0,psaz0,saz1
      complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp0,sazh,saz1_temp
      
      
      !!!!!!!! pardiso
      integer(8),dimension(:,:),allocatable :: pt,pt2
      integer,dimension(:,:),allocatable :: iparm,iparm2
      integer(8),dimension(:),allocatable :: pt3
      integer,dimension(:),allocatable :: iparm3
      integer :: mtype
      integer :: MAXFCT,MNUM,PHASE,MSGLVL
      integer :: idum
  
      !!!!!!! iterative solver
      !!!! for bicgstab
      logical :: comb,com
      double precision, dimension(:),allocatable::nres,norm
      integer :: linloops
      double precision :: lintargeterror
      integer(8)  :: fout
      complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
      complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bworkp1_temp,bworkp2_temp
      integer :: ijob2,j1,j2,infoloc3
      
      CHARACTER(len=:), dimension(:), allocatable :: matdescrb
      CHARACTER(len=:) ,dimension(:), allocatable :: matdescra
  
      allocate(character(len=1) :: matdescra(6))
      allocate(character(len=1) :: matdescrb(6))
  
      matdescra=(/'G','X','X','F','X','X'/) !!! general
      matdescrb=(/'S','L','N','F','X','X'/) !!! symmetric
  
  
  
  
      !!!! build A0 and B0 from A and B !!!!
      nnz0=0
      do i=1,N0
          do j=isa(i),isa(i+1)-1
              if (jsa(j)<=N0) nnz0=nnz0+1
          enddo
      enddo
  
      allocate(isa0(N0+1),jsa0(nnz0),sa0(nnz0),sb0(nnz0))
      isa0(1)=1
      k=0
      do i=1,N0
          do j=isa(i),isa(i+1)-1
              if (jsa(j)<=N0) then
                  k=k+1
                  jsa0(k)=jsa(j)
                  sa0(k)=sa(j)
                  sb0(k)=sb(j)
              end if
          enddo
          isa0(i+1)=k+1
      enddo
  
      allocate(isa0_pntrb(N0),isa0_pntre(N0))
      isa0_pntrb(:)=isa0(1:N0)
      isa0_pntre(:)=isa0(2:N0+1)
  
  
  
      !!!! build A1 and B1 from A and B !!!!
      nnz1=0
      do i=N0+1,N0+N1
          do j=isa(i),isa(i+1)-1
              if (jsa(j)>N0) nnz1=nnz1+1
          enddo
      enddo
  
      allocate(isa1(N1+1),jsa1(nnz1),sa1(nnz1),sb1(nnz1))
      isa1(1)=1
      k=0
      do i=N0+1,N0+N1
          do j=isa(i),isa(i+1)-1
              if (jsa(j)>N0) then
                  k=k+1
                  jsa1(k)=jsa(j)-N0
                  sa1(k)=sa(j)
                  sb1(k)=sb(j)
              end if
          enddo
          isa1(i+1-N0)=k+1
      enddo
  
  
  
      !!!! build h and Bh from A and B !!!!
      nnzh=0
      do i=1,N0
          do j=isa(i),isa(i+1)-1
              if (jsa(j)>N0) nnzh=nnzh+1
          enddo
      enddo
  
      allocate(isah(N0+1),jsah(nnzh),sah(nnzh),sbh(nnzh))
      isah(1)=1
      k=0
      do i=1,N0
          do j=isa(i),isa(i+1)-1
              if (jsa(j)>N0) then
                  k=k+1
                  jsah(k)=jsa(j)-N0
                  sah(k)=sa(j)
                  sbh(k)=sb(j)
              end if
          enddo
          isah(i+1)=k+1
      enddo
  
      allocate(isah_pntrb(N0),isah_pntre(N0))
      isah_pntrb(:)=isah(1:N0)
      isah_pntre(:)=isah(2:N0+1)




    !!!! build A0_periodic matrix from A0 !!!!
    !!!! build B0_periodic matrix from B0 !!!!
    do i=N0_prime+1,N0
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=N0_prime) then
                do k=isa0(i-N0_prime),isa0(i-N0_prime+1)-1
                    if (jsa0(k)==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            else if ((jsa0(j)>N0_prime).and.(jsa0(j)<=N0)) then
                do k=isa0(i-N0_prime),isa0(i-N0_prime+1)-1
                    if (jsa0(k)+N0_prime==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            end if
        enddo
    enddo

    do i=1,N0_prime
        do j=isa0(i),isa0(i+1)-1
            if ((jsa0(j)>N0_prime).and.(jsa0(j)<=N0)) then
                do k=isa0(i),isa0(i+1)-1
                    if (jsa0(k)+N0_prime==jsa0(j)) then
                        sa0(k)=sa0(k)+sa0(j)
                        sb0(k)=sb0(k)+sb0(j)
                    end if
                enddo
            end if
        enddo
    enddo



    nnz0_pbc=0
    do i=1,N0_prime
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=N0_prime) nnz0_pbc=nnz0_pbc+1
        enddo
    enddo

    allocate(isa0_pbc(N0_prime+1),jsa0_pbc(nnz0_pbc),sa0_pbc(nnz0_pbc),sb0_pbc(nnz0_pbc))
    isa0_pbc(1)=1
    k=0
    do i=1,N0_prime
        do j=isa0(i),isa0(i+1)-1
            if (jsa0(j)<=N0_prime) then
                k=k+1
                jsa0_pbc(k)=jsa0(j)
                sa0_pbc(k)=sa0(j)
                sb0_pbc(k)=sb0(j)
            end if
        enddo
        isa0_pbc(i+1)=k+1
    enddo


    ! allocate(isa0_pbc_pntrb(N0_prime),isa0_pbc_pntre(N0_prime))
    ! isa0_pbc_pntrb(:)=isa0_pbc(1:N0_prime)
    ! isa0_pbc_pntre(:)=isa0_pbc(2:N0_prime+1)

    ! do i=1,N0_prime
    !     do j=isa0_pbc(i),isa0_pbc(i+1)-1
    !         sb0_pbc(j)=sb2(j)
    !     enddo
    ! enddo



    ! call build_csr_pbc(N0,N0-N0_prime,N0_prime-(N0-N0_prime),sa0,isa0,jsa0,sa0_pbc,isa0_pbc,jsa0_pbc,i)
    ! call build_csr_pbc(N0,N0-N0_prime,N0_prime-(N0-N0_prime),sb0,isa0,jsa0,sb0_pbc,isa0_pbc,jsa0_pbc,i)
    ! nnz0_pbc = size(sa0_pbc)


    call build_block_identity_csr(N0,N0_prime,isp,jsp,sp,i)
      
      
      
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!! CALL NFEAST
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
      
      !!!!!!!!!!!!  FEAST
      call feastinit(fpm)
      fpm(1)=1 ! change from default (printing info on screen)
      fpm(8)=12!12!32!16!128!64!16!32!16 ! number of contour points
      fpm(15)=1 !! 1 needed for synev
      fpm(16)=0 !! 0 - Gaussian,  1 - Trapezoidal
      fpm(42)=0 ! double (0) or single (1) precision
  
      fpm(45)=8!4!8!4 ! precision bicgstab
      fpm(46)=1000 ! number ofiterations
  
      fpm(4)=50
  
  
  
      ! !! feast output  
      ! allocate(E(1:M0))     ! Eigenvalue
      ! allocate(X(1:N0,1:M0)) ! Eigenvectors
      ! allocate(res(1:M0))   ! Residual
      
      
      !!!  store factorization
      nfact=1
      if (fpm(10)==1) nfact=fpm(8) 
      allocate(ipivloc(N0_prime,nfact))
  
  
      !! RCI work-array
      allocate(zAq(M0,M0))
      allocate(zBq(M0,M0))
      allocate(work(N0_prime,M0))
      allocate(zwork(N0_prime,2*M0))
      
      
      allocate(zaux(N0_prime,M0))
  


  
      allocate(saz0(nnz0_pbc,nfact))
      allocate(psaz0(nnz0_pbc,nfact))
      allocate(saztemp0(nnz0_pbc))
  
      allocate(work_temp0(N1,1))
      allocate(work_temp1(N1,1))
      allocate(work_temp2(N0,1))
      allocate(workp1_temp(N0,1))
      allocate(workp2_temp(N0_prime,1))
  
      allocate(sazh(nnzh))
      allocate(saz1(nnz1,nfact))
      allocate(saz1_temp(nnz1))
      
      
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!  pardiso initialization
      !!!!!!!!  use same factorization for (normal+transpose solve)  
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      MAXFCT=1 
      MNUM=1
      MTYPE=3      ! complex and structurely symmetric
      allocate(pt(64,nfact))
      allocate(iparm(64,nfact))
      allocate(pt2(64,nfact))
      allocate(iparm2(64,nfact))
      do i=1,nfact !! multiple factorization
          pt(:,i)=0
          pt2(:,i)=0
          call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
          call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
      end do
      allocate(pt3(64))
      allocate(iparm3(64))
      pt3=0
      call pardisoinit(PT3(1),MTYPE,IPARM3(1))
      !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
      !IPARM(4)=11 !CGS solver
      IPARM(25,:)=1 ! parallel omp rhs solve
      IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
      IPARM2(25,:)=1 ! parallel omp rhs solve
      IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
      IPARM3(25)=1 ! parallel omp rhs solve
      IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
      !!!!!!!!!!!!
      if (fpm(64)==1) then
          do i=1,64
              if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
          enddo
      endif
      !!!!!!!!!!!!
      IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
      IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
      IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
      MSGLVL=0!0 !0- no output, 1- output
      !PHASE=11 ! symbolic factorization (do it only once)
      
      
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !! for bicgstab
      allocate(nres(M0))
      comb=.false.
      linloops=10000
      com=.false. !default
      if (fpm(1)/=0) com=.true.
      if (fpm(1)<0) then
          fout=abs(fpm(1))+200!fpm(60) !!file id name
      else
          fout=6 !screen
      endif
      
      com=.false.
      
      !! bicgstab-rci     
      allocate(bwork1(N0_prime,7*M0))
      allocate(bwork2(M0,4))   
  
      allocate(bwork0_temp(N0,M0))
      allocate(bwork1_temp(N1,M0))
      allocate(bwork2_temp(N1,M0))
      allocate(bworkp1_temp(N0,M0))
      allocate(bworkp2_temp(N0_prime,M0))
      
      
      ijob=-1 ! initialization 
      do while (ijob/=0)
          call zfeast_srcinev(ijob,N0_prime,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
          
          select case(ijob)
              
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      
  
      id=fpm(33) !! id of factorization (for fpm(10) flag) 
  
      saz0(:,id)=Ze*sb0_pbc-sa0_pbc
              
      !!!! Factorize
  
      PHASE=12 !include the symbolic factorization
      psaz0(:,id)=saz0(:,id) ! save preconditioner
      call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N0_prime,psaz0(1,id),isa0_pbc,jsa0_pbc,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
  
  
      saz1(:,id)=Ze*sb1-sa1
      
      call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)
  
      if (infoloc2/=0) then
          info=-2
      end if
              
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
              id=fpm(33)
  
          !!!! direct solver 
          !PHASE=33 ! solve
          !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
          !!!! iterative bicgstab solver
              lintargeterror=10d0**(-fpm(45))
              linloops=fpm(46)
              nres=1.0d0 ! max rhs norm
              zaux(1:N0,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
              !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)
  
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!! RCI bicgstab using ZeI-A as preconditoner
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
          ijob2=-1
          do while (ijob2/=0)
          call zbicgstab_rci(ijob2,N0_prime,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 
  
          select case(ijob2)
              case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
              !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input
  
          !!!! direct solver 
              PHASE=33 ! solve
          IPARM(6,:)=0 ! solution and rhs are separated
          call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N0_prime,psaz0(1,id),isa0_pbc,jsa0_pbc,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
          
          
          case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)
  
  
          call wzcsrmm('U','N',N0_prime,N0_prime,fpm(23),(1.0d0,0.0d0),saz0(1,id),isa0_pbc,jsa0_pbc,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))



          call mkl_zcsrmm('N',N0,fpm(23),N0_prime,(1.0d0,0.0d0),matdescra,sp(1),jsp,isp(1),isp(2),bwork1(1,j1),N0_prime,(0.0d0,0.0d0),bworkp1_temp(1,1),N0)
  
          sazh(:)=Ze*sbh-sah
  
          call mkl_zcsrmm('T',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bworkp1_temp(1,1),N0,(0.0d0,0.0d0),bwork1_temp(1,1),N1)
  
          PHASE=33
  
          IPARM2(6,:)=0 ! solution and rhs are separated
          call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

          call mkl_zcsrmm('N',N0,fpm(23),N1,(1.0d0,0.0d0),matdescra,sazh(1),jsah,isah_pntrb,isah_pntre,bwork2_temp(1,1),N1,(0.0d0,0.0d0),bwork0_temp(1,1),N0)

          call mkl_zcsrmm('T',N0,fpm(23),N0_prime,(1.0d0,0.0d0),matdescra,sp(1),jsp,isp(1),isp(2),bwork0_temp(1,1),N0,(0.0d0,0.0d0),bworkp2_temp(1,1),N0_prime)
  
          bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)-bworkp2_temp(:,:)
  
          
          end select
          end do
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  
              
              
          call ZCOPY( N0_prime*fpm(23), zaux, 1, zwork, 1 )
  
          fpm(60)=fpm(60)+linloops
          if (com) then
          write(fout,'(A)',advance='no') '  #it  '
          write(fout,'(I4)',advance='no') linloops
          write(fout,'(A)',advance='no') '; res min='
          write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
          write(fout,'(A)',advance='no') '; res max='
          write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
          write(fout,*)
          endif
  
          
          
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
          case(33) !! compute norm at Ze  ||T(Ze)||
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
      !!! Add the contribution of the energy to the matrix (Ae<=EI-A)
  
          saztemp0(:)=Ze*sb0_pbc-sa0_pbc
  
          Ze=0.0d0
          do i=1,N0_prime
              do k=isa0_pbc(i),isa0_pbc(i+1)-1
                  ! if (ujsa0(ii)==i) then
                      Ze=Ze+abs(saztemp0(k))**2
                  ! else
                  !     Ze=Ze+2*abs(saztemp(ii))**2
                  ! end if
              enddo
          end do
          Ze=sqrt(Ze)
  
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
          case(30) !! perform multiplication
              
              !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)
              
              !!!!
              do i=1,fpm(23)
  
                  print *,E(i),res(i)
  
                  saztemp0(:)=E(i)*sb0_pbc-sa0_pbc
  
                  call mkl_zcsrmm('N',N0_prime,1,N0_prime,(-1.0d0,0.0d0),matdescra,saztemp0,jsa0_pbc,isa0_pbc(1),isa0_pbc(2),X(1,i),N0_prime,(0.0d0,0.0d0),work(1,i),N0_prime)


                  call mkl_zcsrmm('N',N0,1,N0_prime,(1.0d0,0.0d0),matdescra,sp(1),jsp,isp(1),isp(2),X(1,i),N0_prime,(0.0d0,0.0d0),workp1_temp(1,1),N0)
  
                  sazh(:)=E(i)*sbh-sah
  
                  call mkl_zcsrmm('T',N0,1,N1,(1.0d0,0.0d0),matdescra,sazh,jsah,isah_pntrb,isah_pntre,workp1_temp(1,1),N0,(0.0d0,0.0d0),work_temp1(1,1),N1)
  
                  saz1_temp(:)=E(i)*sb1-sa1
  
                  PHASE=13
  
              IPARM3(6)=0 ! solution and rhs are separated
              call PARDISO(PT3(1),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1_temp,isa1,jsa1,idum,1,IPARM3(1),MSGLVL,work_temp1(1,1),work_temp0(1,1),infoloc3)
  
              call mkl_zcsrmm('N',N0,1,N1,(1.0d0,0.0d0),matdescra,sazh,jsah,isah_pntrb,isah_pntre,work_temp0(1,1),N1,(0.0d0,0.0d0),work_temp2(1,1),N0)

              call mkl_zcsrmm('T',N0,1,N0_prime,(1.0d0,0.0d0),matdescra,sp(1),jsp,isp(1),isp(2),work_temp2(1,1),N0,(0.0d0,0.0d0),workp2_temp(1,1),N0_prime)
  
              work(:,i)=work(:,i)+workp2_temp(:,1)
  
      end do
      end select
      end do
  
  
  
  
  
  
      !!!! matrix
      deallocate(matdescra)
      deallocate(matdescrb)
      deallocate(isa0,jsa0,sa0,sb0)
      deallocate(isa0_pntrb,isa0_pntre)
      deallocate(isa1,jsa1,sa1,sb1)
      deallocate(isah,jsah,sah,sbh)
      deallocate(isah_pntrb,isah_pntre)
  
  
  
  
      !!!! FEAST
      deallocate(ipivloc)
      deallocate(zAq)
      deallocate(zBq)
      deallocate(work)
      deallocate(zwork)
      deallocate(zaux)
      deallocate(saz0)
      deallocate(psaz0)
      deallocate(saztemp0)
      deallocate(work_temp0)
      deallocate(work_temp1)
      deallocate(workp1_temp)
      deallocate(workp2_temp)
      deallocate(sazh)
      deallocate(saz1)
      deallocate(saz1_temp)
      deallocate(pt)
      deallocate(iparm)
      deallocate(pt2)
      deallocate(iparm2)
      deallocate(pt3)
      deallocate(iparm3)
      deallocate(nres)
      deallocate(bwork1)
      deallocate(bwork2)   
      deallocate(bwork1_temp)
      deallocate(bwork2_temp)
      deallocate(bworkp1_temp)
      deallocate(bworkp2_temp)
  
  
  
  
  end subroutine zfeast_scsrnev_sigma_pbc








  subroutine dfeast_srci_HartreeFock1(UPLO,N,Ne,Nquadrature,A,sa,sb,isa,jsa,psii_g,Nstates,Nbc,BC,fpm,Emin,Emax,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,Ne,Nquadrature
    integer,dimension(:),intent(in) :: isa
    double precision,dimension(:),intent(in) :: A,sa,sb
    integer,dimension(:),intent(in) :: jsa
    double precision,dimension(:,:),intent(in) :: psii_g
    integer,intent(in) :: Nstates,Nbc
    integer,dimension(Nbc),intent(in) :: BC
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    double precision,dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz

    double precision :: epsout 
    integer :: loop

    double precision,dimension(:,:),allocatable :: X_g,psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    double precision,dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zwork
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zaux
    double precision, dimension(:,:),allocatable :: Aq,Bq,work,work_temp1,work_temp0,work_temp2
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo

    ! print *,nnz

    allocate(A00(nnz))

    A00=A

    do i=1,N
        if (color(i)==111) then
           do j=isa(i),isa(i+1)-1
              ii=jsa(j)
              if (ii/=i) then 
                 A00(j)=0.0d0
              else 
                 A00(j)=1.0d0
              end if
           end do
        else
           do j=isa(i),isa(i+1)-1
              ii=jsa(j)
              if (color(ii)==111)  then 
                 A00(j)=0.0d0
              end if
           end do
        end if
     end do


    ! allocate(psi_g(Ne*Nquadrature,Nstates))
    ! call mkl_dcsrmm('N',Ne*Nquadrature,Nstates,N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
    !         ,psii,N,0.0d0,psi_g,Ne*Nquadrature)




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(3)=9
    fpm(4)=50
    fpm(6)=0



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(Aq(M0,M0))
    allocate(Bq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   

    ! allocate(bwork1_temp(N,M0))
    allocate(work_temp1(N,M0))






    allocate(X_g(Ne*Nquadrature,M0))
    
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        ! call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        call dfeast_srci(ijob,N,Ze,work,zwork,Aq,Bq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        ! case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
        !     id=fpm(33)

        !     PHASE=33
        !     IPARM(12,id)=1 ! transpose conjugate solve
        !     IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
        !     call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

        !     if (infoloc2/=0) then
        !         info=-2
        !         return
        !      end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            do i=1,fpm(25)
                print *,E(i),res(i)
            enddo

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescrb,sa(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)


            ! ! !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            ! ! call ZSYMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! call ZHEMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+work_temp1(:,:)

            !!!! set BC !!!!

            call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ,X(1,fpm(24)),N,0.0d0,X_g,Ne*Nquadrature)

            call compute_VxY_real(N,Ne,Nquadrature,Nstates,fpm(25),Nbc,BC,A00,isa,jsa,psii_g,X_g,work_temp1)

            work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(:,:)



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,sb,jsa,isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work(1,fpm(24)),N)

        end select
    end do




    ! print *,'toto'

    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine dfeast_srci_HartreeFock1


  subroutine dfeast_srci_Casida(UPLO,N,sa,sb,isa,jsa,casida_Kx,R_half,fpm,Emin,Emax,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N
    integer,dimension(:),intent(in) :: isa
    double precision,dimension(:),intent(in) :: sa,sb
    integer,dimension(:),intent(in) :: jsa
    double precision,dimension(:,:),intent(in) :: casida_Kx
    double precision,dimension(:),intent(in) :: R_half
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    double precision,dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l
    integer :: nnz

    double precision :: epsout 
    integer :: loop

    ! double precision,dimension(:,:),allocatable :: X_g,psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    ! double precision,dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zwork
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable :: zaux
    double precision, dimension(:,:),allocatable :: Aq,Bq,work,work_temp1,work_temp0,work_temp2
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    ! nnz=0
    ! do i=1,N
    !     do j=isa(i),isa(i+1)-1
    !         nnz=nnz+1
    !     enddo
    ! enddo

    nnz=isa(N+1)-1

    ! print *,nnz

    ! allocate(A00(nnz))

    ! A00=A

    ! do i=1,N
    !     if (color(i)==111) then
    !        do j=isa(i),isa(i+1)-1
    !           ii=jsa(j)
    !           if (ii/=i) then 
    !              A00(j)=0.0d0
    !           else 
    !              A00(j)=1.0d0
    !           end if
    !        end do
    !     else
    !        do j=isa(i),isa(i+1)-1
    !           ii=jsa(j)
    !           if (color(ii)==111)  then 
    !              A00(j)=0.0d0
    !           end if
    !        end do
    !     end if
    !  end do


    ! allocate(psi_g(Ne*Nquadrature,Nstates))
    ! call mkl_dcsrmm('N',Ne*Nquadrature,Nstates,N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
    !         ,psii,N,0.0d0,psi_g,Ne*Nquadrature)




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=8!16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(3)=6
    fpm(4)=50
    fpm(6)=0



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(Aq(M0,M0))
    allocate(Bq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   

    ! allocate(bwork1_temp(N,M0))
    allocate(work_temp1(N,M0))
    allocate(work_temp0(N,M0))
    allocate(work_temp2(N,M0))






    ! allocate(X_g(Ne*Nquadrature,M0))
    
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        ! call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        call dfeast_srci(ijob,N,Ze,work,zwork,Aq,Bq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            print *,'10 start'

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if

            print *,'10 finish'
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            print *,'11 start'

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            print *,'11 finish'

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        ! case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
        !     id=fpm(33)

        !     PHASE=33
        !     IPARM(12,id)=1 ! transpose conjugate solve
        !     IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
        !     call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

        !     if (infoloc2/=0) then
        !         info=-2
        !         return
        !      end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            print *,'30 start'

            do i=1,10!fpm(25)
                print *,E(i),res(i)
            enddo
            do i=1,10!fpm(25)
                print *,E(fpm(25)-10+i),res(fpm(25)-10+i)
            enddo

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,sa(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work(1,fpm(24)),N)


            !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,R_half(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work_temp0(1,1),N)

            call DSYMM('L','U',N,fpm(25),1.0d0,casida_Kx(1,1),N,work_temp0(1,1),N,0.0d0,work_temp1(1,1),N)
            
            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,R_half(1),jsa,isa(1),isa(2),work_temp1(1,1),N,0.0d0,work_temp2(1,1),N)

            work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+work_temp2(:,1:fpm(25))

            ! !!!! set BC !!!!

            ! call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ! ,X(1,fpm(24)),N,0.0d0,X_g,Ne*Nquadrature)

            ! call compute_VxY_real(N,Ne,Nquadrature,Nstates,fpm(25),Nbc,BC,A00,isa,jsa,psii_g,X_g,work_temp1)

            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(:,:)

            print *,'30 finish'



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            print *,'40 start'

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,sb,jsa,isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work(1,fpm(24)),N)

            print *,'40 finish'

        end select
    end do




    ! print *,'toto'

    !!!! matrix
    ! deallocate(matdescra)
    ! deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine dfeast_srci_Casida




  subroutine zfeast_hrci_HartreeFock1(UPLO,N,Ne,Nquadrature,A,sa,sb,isa,jsa,psi,Nstates,Nbc,BC,fpm,Emin,Emax,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,Ne,Nquadrature
    integer,dimension(:),intent(in) :: isa
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: A,sa,sb
    integer,dimension(:),intent(in) :: jsa
    double precision,dimension(:,:),intent(in) :: psi
    integer,intent(in) :: Nstates,Nbc
    integer,dimension(Nbc),intent(in) :: BC
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz

    double precision :: epsout 
    integer :: loop

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g,psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,zBq,zAq,work,work_temp1,work_temp0,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    ! double precision, dimension(:,:),allocatable :: Aq,Bq
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo

    print *,nnz

    allocate(A00(nnz))

    A00=A*ZONE

    do i=1,N
        if (color(i)==111) then
           do j=isa(i),isa(i+1)-1
              ii=jsa(j)
              if (ii/=i) then 
                 A00(j)=(0.0d0,0.0d0)
              else 
                 A00(j)=(1.0d0,0.0d0)
              end if
           end do
        else
           do j=isa(i),isa(i+1)-1
              ii=jsa(j)
              if (color(ii)==111)  then 
                 A00(j)=(0.0d0,0.0d0)
              end if
           end do
        end if
     end do


    allocate(psi_g(Ne*Nquadrature,Nstates))
    call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,N,(1.0d0,0.0d0),matdescra,NnToNg*(1.0d0,0.0d0),NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ,psi*ZONE,N,(0.0d0,0.0d0),psi_g,Ne*Nquadrature)




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(3)=9
    fpm(4)=50
    fpm(6)=0



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(N,7*M0))
    allocate(bwork2(M0,4))   

    allocate(bwork1_temp(N,M0))
    allocate(work_temp1(N,M0))






    allocate(X_g(Ne*Nquadrature,M0))
    
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
            id=fpm(33)

            PHASE=33
            IPARM(12,id)=1 ! transpose conjugate solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            if (infoloc2/=0) then
                info=-2
                return
             end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sa(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)


            ! ! !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            ! ! call ZSYMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! call ZHEMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+work_temp1(:,:)



            !!!! set BC !!!!

            call mkl_zcsrmm('N',Ne*Nquadrature,fpm(25),N,(1.0d0,0.0d0),matdescra,NnToNg*(1.0d0,0.0d0),NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ,X(1,fpm(24)),N,(0.0d0,0.0d0),X_g,Ne*Nquadrature)

            call compute_VxY(N,Ne,Nquadrature,Nstates,fpm(25),Nbc,BC,A00,isa,jsa,psi_g,X_g,work_temp1)

            work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(:,:)



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sb,jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)

        end select
    end do




    ! print *,'toto'

    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine zfeast_hrci_HartreeFock1



  subroutine dfeast_srci_HartreeFock1_band(UPLO,N,Ne,Nquadrature,Nnn,sa00,sa0,isa0,jsa0,sa,sb,isa,jsa,psi_nn,psi_gg,Nstates,Nl,lc,k_vector,Nbc2,BC2,fpm,Emin,Emax,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,Ne,Nquadrature,Nnn
    double precision,dimension(:),intent(in) :: sa0,sa00
    integer,dimension(:),intent(in) :: isa0
    integer,dimension(:),intent(in) :: jsa0
    double precision,dimension(:),intent(in) :: sa,sb
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    integer,dimension(1:3),intent(in) :: Nl
    double precision,dimension(1:3),intent(in) :: lc
    double precision,dimension(1:3),intent(in) :: k_vector
    double precision,dimension(Nnn,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi_nn
    double precision,dimension(Ne*Nquadrature,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi_gg
    integer,intent(in) :: Nstates,Nbc2
    integer,dimension(Nbc2),intent(in) :: BC2
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    double precision,dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l,lx,ly,lz

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz,nnz0

    double precision :: epsout 
    integer :: loop

    integer :: nb_unitcell

    double precision,dimension(:,:),allocatable :: X_extended
    double precision,dimension(:,:),allocatable :: X_g
    double precision,dimension(:,:,:),allocatable :: psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    double precision,dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork!,zBq,zAq
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    double precision, dimension(:,:),allocatable :: Aq,Bq,work,work_temp1,work_temp0,work_temp2
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    ! !!!!!!! iterative solver
    ! !!!! for bicgstab
    ! logical :: comb,com
    ! double precision, dimension(:),allocatable::nres,norm
    ! integer :: linloops
    ! double precision :: lintargeterror
    ! integer(8)  :: fout
    ! complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    ! integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo



    nnz0=0
    do i=1,Nnn
        do j=isa0(i),isa0(i+1)-1
            nnz0=nnz0+1
        enddo
    enddo

    ! print *,nnz

    ! allocate(A00(nnz0))

    ! A00=sa0!*ZONE

    ! do i=1,Nnn
    !     if (color2(i)==111) then
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (ii/=i) then 
    !              A00(j)=(0.0d0,0.0d0)
    !           else 
    !              A00(j)=(1.0d0,0.0d0)
    !           end if
    !        end do
    !     else
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (color2(ii)==111)  then 
    !              A00(j)=(0.0d0,0.0d0)
    !           end if
    !        end do
    !     end if
    ! end do


    ! allocate(psi_g(Ne*Nquadrature,Nstates))
    ! call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,N,(1.0d0,0.0d0),matdescra,NnToNg*(1.0d0,0.0d0),NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
    !         ,psi*ZONE,N,(0.0d0,0.0d0),psi_g,Ne*Nquadrature)
    
    nb_unitcell=(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)
    ! allocate(psi_g(Ne*Nquadrature,Nstates,nb_unitcell))

    ! j=0
    ! do lx=-Nl(1),Nl(1),1
    !     do ly=-Nl(2),Nl(2),1
    !         do lz=-Nl(3),Nl(3),1

    !             j=j+1
    !             call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,Nnn,(1.0d0,0.0d0),matdescra&
    !             ,NnToNg_pbc*(1.0d0,0.0d0),NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
    !                     ,psi(:,:,j)*ZONE,Nnn,(0.0d0,0.0d0),psi_g(:,:,j),Ne*Nquadrature)

    !         enddo
    !     enddo
    ! enddo

    
    print *,'initialization1 finish'


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(4)=50
    fpm(6)=0
    fpm(3)=9

    ! fpm(5)=1

    ! X(1:N,1:M0)=0.0d0
    ! do i=1,M0
    !     X(i,i)=1.0d0
    ! enddo

    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(Aq(M0,M0))
    allocate(Bq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    ! !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   
    ! allocate(bwork1_temp(N,M0))


    allocate(work_temp1(Nnn,M0))






    allocate(X_extended(Nnn,M0))
    allocate(X_g(Ne*Nquadrature,M0))
    
    
    print *,'initialization2 finish'
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        ! call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        call dfeast_srci(ijob,N,Ze,work,zwork,Aq,Bq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        ! case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
        !     id=fpm(33)

        !     PHASE=33
        !     IPARM(12,id)=1 ! transpose conjugate solve
        !     IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
        !     call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

        !     if (infoloc2/=0) then
        !         info=-2
        !         return
        !      end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            do i=1,fpm(25)
                print *,E(i),res(i)
            enddo

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,sa(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work(1,fpm(24)),N)


            ! call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ! ,X(1,fpm(24)),N,0.0d0,X_g,Ne*Nquadrature)

            ! call compute_VxY_real(N,Ne,Nquadrature,Nstates,fpm(25),Nbc,BC,A00,isa,jsa,psii_g,X_g,work_temp1)

            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(:,:)


            !!! compute VxY_band !!!!
            print *,'compute VxY_band'

            !!! X should be extended to satisfy PBC
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)

            call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),Nnn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
            ,X_extended,Nnn,0.0d0,X_g,Ne*Nquadrature)

            work_temp1=0.0d0
            ! call compute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_temp(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            call compute_VxY_band_real(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)
            ! call compute_VxY_band_real2(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)

            print *,'VxY_band finish'

            !!!!! fold back to the PBC mesh
            work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(N+1:Nnn,1:fpm(25))
            ! work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(1:(Nnn-N),1:fpm(25))
            work(1:N,fpm(24):fpm(24)+fpm(25)-1)=work(1:N,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(1:N,1:fpm(25))



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_dcsrmm('N',N,fpm(25),N,1.0d0,matdescra,sb(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,0.0d0,work(1,fpm(24)),N)


        end select
    end do




    ! print *,'toto'

    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine dfeast_srci_HartreeFock1_band



  subroutine zfeast_grci_HartreeFock1_band(UPLO,N,Ne,Nquadrature,Nnn,sa00,sa0,isa0,jsa0,sa,sb,isa,jsa,psi_nn,psi_gg,Nstates,Nl,lc,k_vector,Nbc2,BC2,fpm,Emid,r,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,Ne,Nquadrature,Nnn
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa0,sa00
    integer,dimension(:),intent(in) :: isa0
    integer,dimension(:),intent(in) :: jsa0
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    integer,dimension(1:3),intent(in) :: Nl
    double precision,dimension(1:3),intent(in) :: lc
    double precision,dimension(1:3),intent(in) :: k_vector
    double precision,dimension(Nnn,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi_nn
    double precision,dimension(Ne*Nquadrature,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi_gg
    integer,intent(in) :: Nstates,Nbc2
    integer,dimension(Nbc2),intent(in) :: BC2
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=(kind(1.0d0))),dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l,lx,ly,lz

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz,nnz0

    double precision :: epsout 
    integer :: loop

    integer :: nb_unitcell

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_extended
    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g
    double precision,dimension(:,:,:),allocatable :: psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    double precision,dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,zBq,zAq,work,work_temp1,work_temp0,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    ! double precision, dimension(:,:),allocatable :: Aq,Bq,work,work_temp1,work_temp0,work_temp2
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    ! !!!!!!! iterative solver
    ! !!!! for bicgstab
    ! logical :: comb,com
    ! double precision, dimension(:),allocatable::nres,norm
    ! integer :: linloops
    ! double precision :: lintargeterror
    ! integer(8)  :: fout
    ! complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    ! integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo



    nnz0=0
    do i=1,Nnn
        do j=isa0(i),isa0(i+1)-1
            nnz0=nnz0+1
        enddo
    enddo

    ! print *,nnz

    ! allocate(A00(nnz0))

    ! A00=sa0!*ZONE

    ! do i=1,Nnn
    !     if (color2(i)==111) then
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (ii/=i) then 
    !              A00(j)=(0.0d0,0.0d0)
    !           else 
    !              A00(j)=(1.0d0,0.0d0)
    !           end if
    !        end do
    !     else
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (color2(ii)==111)  then 
    !              A00(j)=(0.0d0,0.0d0)
    !           end if
    !        end do
    !     end if
    ! end do


    ! allocate(psi_g(Ne*Nquadrature,Nstates))
    ! call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,N,(1.0d0,0.0d0),matdescra,NnToNg*(1.0d0,0.0d0),NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
    !         ,psi*ZONE,N,(0.0d0,0.0d0),psi_g,Ne*Nquadrature)
    
    nb_unitcell=(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)
    ! allocate(psi_g(Ne*Nquadrature,Nstates,nb_unitcell))

    ! j=0
    ! do lx=-Nl(1),Nl(1),1
    !     do ly=-Nl(2),Nl(2),1
    !         do lz=-Nl(3),Nl(3),1

    !             j=j+1
    !             call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,Nnn,(1.0d0,0.0d0),matdescra&
    !             ,NnToNg_pbc*(1.0d0,0.0d0),NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
    !                     ,psi(:,:,j)*ZONE,Nnn,(0.0d0,0.0d0),psi_g(:,:,j),Ne*Nquadrature)

    !         enddo
    !     enddo
    ! enddo

    
    print *,'initialization1 finish'


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(4)=50
    fpm(6)=0
    fpm(15)=0 ! two-sided contour
    fpm(16)=1
    fpm(18)=100

    ! fpm(5)=1

    ! X(1:N,1:M0)=0.0d0
    ! do i=1,M0
    !     X(i,i)=1.0d0
    ! enddo

    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=13      ! complex hermitian
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    ! !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   
    ! allocate(bwork1_temp(N,M0))


    allocate(work_temp1(Nnn,M0))






    allocate(X_extended(Nnn,M0))
    allocate(X_g(Ne*Nquadrature,M0))
    
    
    print *,'initialization2 finish'
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        ! call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        ! call dfeast_srci(ijob,N,Ze,work,zwork,Aq,Bq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        call zfeast_grci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


        ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        ! case(20) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      
    
        !     id=fpm(33) !! id of factorization (for fpm(10) flag) 

        !     saz(:,id)=Ze*sb-sa
                    
        !     !!!! Factorize

        !     PHASE=12 !include the symbolic factorization
        !     psaz(:,id)=saz(:,id) ! save preconditioner
        !     call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


        !     if (infoloc2/=0) then
        !         info=-2
        !     end if


        case(21)

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=2 ! take A^H - complex conjugate
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            do i=1,fpm(25)
                print *,E(i),res(i)
            enddo

            call mkl_zcsrmm('N',N,fpm(25),N,ZONE,matdescra,sa(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,ZZERO,work(1,fpm(24)),N)


            ! call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),N,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
            ! ,X(1,fpm(24)),N,0.0d0,X_g,Ne*Nquadrature)

            ! call compute_VxY_real(N,Ne,Nquadrature,Nstates,fpm(25),Nbc,BC,A00,isa,jsa,psii_g,X_g,work_temp1)

            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(:,:)


            !!! compute VxY_band !!!!
            print *,'compute VxY_band'

            !!! X should be extended to satisfy PBC
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)

            call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),Nnn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
            ,X_extended,Nnn,0.0d0,X_g,Ne*Nquadrature)

            work_temp1=0.0d0
            ! call compute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_temp(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_real(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)
            call zcompute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)

            print *,'VxY_band finish'

            !!!!! fold back to the PBC mesh
            work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(N+1:Nnn,1:fpm(25))
            ! work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(1:(Nnn-N),1:fpm(25))
            work(1:N,fpm(24):fpm(24)+fpm(25)-1)=work(1:N,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(1:N,1:fpm(25))


        case(31)

            call mkl_zcsrmm('C',N,fpm(25),N,ZONE,matdescra,sa(1),jsa(1),isa(1),isa(2),X(1,fpm(34)),N,ZZERO,work(1,fpm(34)),N)

            !!! compute VxY_band !!!!
            print *,'compute VxY_band - CC'

            !!! X should be extended to satisfy PBC
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(34):fpm(34)+fpm(35)-1)
            X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(34):fpm(34)+fpm(35)-1)

            call mkl_dcsrmm('N',Ne*Nquadrature,fpm(25),Nnn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
            ,X_extended,Nnn,0.0d0,X_g,Ne*Nquadrature)

            work_temp1=0.0d0
            ! call compute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_temp(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_real(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)
            call zcompute_VxY_band_complexconjugate(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_nn,psi_gg,X_extended,X_g,work_temp1)
            
            print *,'VxY_band finish - CC'

            !!!!! fold back to the PBC mesh
            work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(N+1:Nnn,1:fpm(25))
            ! work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(1:(Nnn-N),1:fpm(25))
            work(1:N,fpm(34):fpm(34)+fpm(35)-1)=work(1:N,fpm(34):fpm(34)+fpm(35)-1)-work_temp1(1:N,1:fpm(25))



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_zcsrmm('N',N,fpm(25),N,ZONE,matdescra,sb(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,ZZERO,work(1,fpm(24)),N)

        case(41) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_dcsrmm('C',N,fpm(25),N,ZONE,matdescra,sb(1),jsa(1),isa(1),isa(2),X(1,fpm(34)),N,ZZERO,work(1,fpm(34)),N)


        end select
    end do




    ! print *,'toto'

    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine zfeast_grci_HartreeFock1_band






  subroutine zfeast_hrci_HartreeFock1_band(UPLO,N,Ne,Nquadrature,Nnn,sa00,sa0,isa0,jsa0,sa,sb,isa,jsa,psi,Nstates,Nl,lc,k_vector,Nbc2,BC2,fpm,Emin,Emax,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N,Ne,Nquadrature,Nnn
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa0,sa00
    integer,dimension(:),intent(in) :: isa0
    integer,dimension(:),intent(in) :: jsa0
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    integer,dimension(1:3),intent(in) :: Nl
    double precision,dimension(1:3),intent(in) :: lc
    double precision,dimension(1:3),intent(in) :: k_vector
    ! double precision,dimension(N,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi
    double precision,dimension(Ne*Nquadrature,Nstates,(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)),intent(in) :: psi
    integer,intent(in) :: Nstates,Nbc2
    integer,dimension(Nbc2),intent(in) :: BC2
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k,ii,jj,kk,l,lx,ly,lz

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz,nnz0

    double precision :: epsout 
    integer :: loop

    integer :: nb_unitcell

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_extended
    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g
    complex(kind=(kind(1.0d0))),dimension(:,:,:),allocatable :: psi_g
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: v_bc
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: A00
    ! complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: density_temp,snq,snq2,snq_g

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,zBq,zAq,work,work_temp1,work_temp0,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    ! double precision, dimension(:,:),allocatable :: Aq,Bq
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    ! !!!!!!! iterative solver
    ! !!!! for bicgstab
    ! logical :: comb,com
    ! double precision, dimension(:),allocatable::nres,norm
    ! integer :: linloops
    ! double precision :: lintargeterror
    ! integer(8)  :: fout
    ! complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    ! integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo



    nnz0=0
    do i=1,Nnn
        do j=isa0(i),isa0(i+1)-1
            nnz0=nnz0+1
        enddo
    enddo

    ! print *,nnz

    ! allocate(A00(nnz0))

    ! A00=sa0!*ZONE

    ! do i=1,Nnn
    !     if (color2(i)==111) then
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (ii/=i) then 
    !              A00(j)=(0.0d0,0.0d0)
    !           else 
    !              A00(j)=(1.0d0,0.0d0)
    !           end if
    !        end do
    !     else
    !        do j=isa0(i),isa0(i+1)-1
    !           ii=jsa0(j)
    !           if (color2(ii)==111)  then 
    !              A00(j)=(0.0d0,0.0d0)
    !           end if
    !        end do
    !     end if
    ! end do


    ! allocate(psi_g(Ne*Nquadrature,Nstates))
    ! call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,N,(1.0d0,0.0d0),matdescra,NnToNg*(1.0d0,0.0d0),NnToNg_JA,NnToNg_IA(1),NnToNg_IA(2)&
    !         ,psi*ZONE,N,(0.0d0,0.0d0),psi_g,Ne*Nquadrature)
    
    nb_unitcell=(2*Nl(1)+1)*(2*Nl(2)+1)*(2*Nl(3)+1)
    ! allocate(psi_g(Ne*Nquadrature,Nstates,nb_unitcell))

    ! j=0
    ! do lx=-Nl(1),Nl(1),1
    !     do ly=-Nl(2),Nl(2),1
    !         do lz=-Nl(3),Nl(3),1

    !             j=j+1
    !             call mkl_zcsrmm('N',Ne*Nquadrature,Nstates,Nnn,(1.0d0,0.0d0),matdescra&
    !             ,NnToNg_pbc*(1.0d0,0.0d0),NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
    !                     ,psi(:,:,j)*ZONE,Nnn,(0.0d0,0.0d0),psi_g(:,:,j),Ne*Nquadrature)

    !         enddo
    !     enddo
    ! enddo

    
    print *,'initialization1 finish'


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(4)=50
    fpm(6)=0

    ! fpm(5)=1

    ! X(1:N,1:M0)=(0.0d0,0.0d0)
    ! do i=1,M0
    !     X(i,i)=(1.0d0,0.0d0)
    ! enddo

    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    ! allocate(pt3(64))
    ! allocate(iparm3(64))
    ! pt3=0
    ! call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    ! IPARM3(25)=1 ! parallel omp rhs solve
    ! IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    ! IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! !! for bicgstab
    ! allocate(nres(M0))
    ! comb=.false.
    ! linloops=10000
    ! com=.false. !default
    ! if (fpm(1)/=0) com=.true.
    ! if (fpm(1)<0) then
    !     fout=abs(fpm(1))+200!fpm(60) !!file id name
    ! else
    !     fout=6 !screen
    ! endif
    
    ! com=.false.
    
    ! !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   
    ! allocate(bwork1_temp(N,M0))


    allocate(work_temp1(Nnn,M0))






    allocate(X_extended(Nnn,M0))
    allocate(X_g(Ne*Nquadrature,M0))
    
    
    print *,'initialization2 finish'
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
            id=fpm(33)

            PHASE=33
            IPARM(12,id)=1 ! transpose conjugate solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            if (infoloc2/=0) then
                info=-2
                return
             end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            do i=1,fpm(25)
                print *,E(i),res(i)
            enddo

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sa(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)


            ! !!! compute VxY_band !!!!
            ! print *,'compute VxY_band'

            ! !!! X should be extended to satisfy PBC
            ! X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)

            ! call mkl_zcsrmm('N',Ne*Nquadrature,fpm(25),Nnn,(1.0d0,0.0d0),matdescra,NnToNg_pbc*(1.0d0,0.0d0),NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
            ! ,X_extended,Nnn,(0.0d0,0.0d0),X_g,Ne*Nquadrature)

            ! work_temp1=ZZERO
            ! ! call compute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_temp(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! ! call compute_VxY_band_real(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,dble(A00),dble(sa0),isa0,jsa0,dble(psi_g),dble(X_g),work_temp1)

            ! print *,'VxY_band finish'

            ! !!!!! fold back to the PBC mesh
            ! work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(N+1:Nnn,1:fpm(25))
            ! work(1:N,fpm(24):fpm(24)+fpm(25)-1)=work(1:N,fpm(24):fpm(24)+fpm(25)-1)-work_temp1(1:N,1:fpm(25))



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sb(1),jsa(1),isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)


        end select
    end do




    ! print *,'toto'

    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
    
    ! print *,'toto'

    ! print *,info
  
  
  
  end subroutine zfeast_hrci_HartreeFock1_band












  subroutine zfeast_hrci_HartreeFock2(UPLO,N,sa,sb,isa,jsa,Vx,fpm,Emin,Emax,M0,E,X,mode,res,info)
    !  Purpose 
    !  =======
    !  FEAST SPARSE INTERFACE
    !  Solve the (A0+(E*Bh-h)(E*B1-A1)^(-1)(E*Bh-h)^T)x0=(A0+Sigma(E))x0=E*B0x0 eigenvalue problem
    ! 
    !  The equation is derived from an original linear eigenvalue problem Ax=EBx 
    !  with     A = | A0   h  |  B = | B0   Bh |   x = |x0| 
    !               | h^T  A1 |      | Bh^T B1 |       |x1|
    ! 
    !  DOUBLE PRECISION version  
    ! 
    !  Arguments
    !  =========
    !  UPLO       (input)       character: specifies whether the full part, or the upper or lower
    !                           triangular part of the matrix(ces) is(are) being supplied.
    !  N          (input)        INTEGER: Size system
    !  N0         (input)        INTEGER: Size A1 system
    !  N1         (input)        INTEGER: Size A2 system
    !  sa         (input)        COMPLEX DOUBLE PRECISION (nnzmax,dmax+1):  Matrices A- CSR format with nnzmax=max of nnz (non-zero elements) among all A sparse matrices
    !  isa        (input)        INTEGER(N+1,dmax+1): CSR row array of Matrices A
    !  jsa        (input)        INTEGER(nnzmax,dmax+1): CSR column array of Matrices A
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!! LIST of FEAST ARGUMENTS COMMON TO ALL FEAST INTERFACES
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !  fpm (input/output) INTEGER(*) : FEAST parameters
    !  epsout     (output)       REAL DOUBLE PRECISION : Error on the trace
    !  loop       (output)       INTEGER : # of iterative loop to reach convergence 
    !  Emid  (input)        COMPLEX DOUBLE PRECISION: search interval
    !   r          (input/output) REAL DOUBLE PRECISION: horizontal radius of the search interval
    !                            comments: (input)  Emid,r dummy variables
    !                                      (output) Emid,r calculated/estimated from custom contour
    !                            expert comments: (input)  Emid,r provided by user if default contour i.e. fpm(29)=1
    !                                             (output) Emid,r unchanged if fpm(29)=1
    !  M0         (input/output) INTEGER: Size subspace
    !  E          (output)       COMPLEX DOUBLE PRECISION(M0)   : Eigenvalues -solution
    !  X          (input/output) COMPLEX DOUBLE PRECISION(N0,M0) : 
    !                                                       On entry: subspace initial guess if fpm(5)=1 
    !                                                       On exit : Eigenvectors-solution
    !  mode       (output)       INTEGER : # of eigenvalues found in the search interval
    !  res        (output)       REAL DOUBLE PRECISION(M0) : Relative Residual of the solution (1-norm)
    !                                                                                 
    !  info       (output)       INTEGER: Error handling (0: successful exit)
    !


    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N
    integer,dimension(:),intent(in) :: isa
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    complex(kind=(kind(1.0d0))),dimension(:,:),intent(in) :: Vx
    integer,dimension(:),intent(in) :: jsa
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz

    double precision :: epsout 
    integer :: loop

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,zBq,zAq,work,work_temp1,work_temp0,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    ! double precision, dimension(:,:),allocatable :: Aq,Bq
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo

    print *,nnz




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=16!8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    ! fpm(16)=1 !! Trapezoidal
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    fpm(3)=6
    fpm(4)=50



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(N,7*M0))
    allocate(bwork2(M0,4))   

    allocate(bwork1_temp(N,M0))
    allocate(work_temp1(N,M0))
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if

            ! go to 111

            ! !!!! direct solver 
            ! !PHASE=33 ! solve
            ! !call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,n,saz(1,id),uisa,ujsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)
            ! !!!! iterative bicgstab solver
            ! lintargeterror=10d0**(-fpm(45))
            ! linloops=fpm(46)
            ! nres=1.0d0 ! max rhs norm
            ! zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            ! !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!! RCI bicgstab using ZeI-A as preconditoner
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
            ! ijob2=-1
            ! do while (ijob2/=0)
            !     call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

            !     select case(ijob2)

            !     case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !     !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !         !!!! direct solver 
            !         PHASE=33 ! solve
            !         IPARM(12,id)=0 ! normal solve
            !         IPARM(6,:)=0 ! solution and rhs are separated
            !         call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
                
                
            !     case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)

            !         call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))

            !         !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            !         call ZSYMM('L','U',N,fpm(23),(-1.0d0,0.0d0),Vx(1,1)*(1.0d0,0.0d0),N,bwork1(1,j1),N,(0.0d0,0.0d0),bwork1_temp,N)
            !         bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp

                
            !     end select
            ! end do
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                
            ! call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

            ! fpm(60)=fpm(60)+linloops
            ! if (com) then
            ! write(fout,'(A)',advance='no') '  #it  '
            ! write(fout,'(I4)',advance='no') linloops
            ! write(fout,'(A)',advance='no') '; res min='
            ! write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
            ! write(fout,'(A)',advance='no') '; res max='
            ! write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
            ! write(fout,*)
            ! endif

            ! 111 continue


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
            id=fpm(33)

            PHASE=33
            IPARM(12,id)=1 ! transpose conjugate solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            if (infoloc2/=0) then
                info=-2
                return
             end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sa(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)

            ! !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            ! call ZSYMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            call ZHEMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)

            work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+work_temp1(:,:)



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sb,jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)

        end select
    end do






    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    !!!! FEAST
    deallocate(ipivloc)
    deallocate(zAq)
    deallocate(zBq)
    deallocate(work)
    deallocate(zwork)
    deallocate(zaux)
    deallocate(saz)
    deallocate(psaz)
    deallocate(saztemp)
    ! deallocate(work_temp0)
    deallocate(work_temp1)
    ! deallocate(sazh)
    ! deallocate(saz1)
    ! deallocate(saz1_temp)
    deallocate(pt)
    deallocate(iparm)
    deallocate(pt2)
    deallocate(iparm2)
    deallocate(pt3)
    deallocate(iparm3)
    deallocate(nres)
    deallocate(bwork1)
    deallocate(bwork2)   
    deallocate(bwork1_temp)
    ! deallocate(bwork2_temp)
  
  
  
  
  end subroutine zfeast_hrci_HartreeFock2




  




  subroutine zfeast_hrci_HartreeFock2_band(UPLO,N,sa,sb,isa,jsa,v_bare,psi_g,point_g,Nnn,Nnn_vertex,Nnn_vertex2,Nnn_edge,Nnn_face,Nee,Nquadrature,Nlocal,Nstates,Nbc2,BC2,Nl,lc,k_vector,isa0,jsa0,fpm,Emin,Emax,M0,E,X,mode,res,info)
    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    complex(kind=(kind(1.0d0))),dimension(:,:,:),intent(in) :: v_bare
    double precision,dimension(:,:,:),intent(in) :: psi_g
    double precision,dimension(:,:),intent(in) :: point_g
    integer,intent(in) :: Nnn,Nee,Nquadrature,Nlocal,Nstates,Nbc2,Nnn_vertex,Nnn_edge,Nnn_face,Nnn_vertex2
    integer,dimension(:),intent(in) :: BC2
    integer,dimension(:),intent(in) :: Nl
    double precision,dimension(:,:),intent(in) :: lc
    double precision,dimension(:),intent(in) :: k_vector
    integer,dimension(:),intent(in) :: isa0,jsa0
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    double precision,intent(in) :: Emin,Emax
    ! double precision,intent(in) :: r
    integer,intent(in) :: M0
    double precision,dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    integer :: i,j,k

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh
    integer :: nnz

    double precision :: epsout 
    integer :: loop

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,zBq,zAq,work,work_temp1,work_temp0,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    ! double precision, dimension(:,:),allocatable :: Aq,Bq
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_extended
    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz!,saz1
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=0
    do i=1,N
        do j=isa(i),isa(i+1)-1
            nnz=nnz+1
        enddo
    enddo

    ! print *,nnz




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=8!32!16!128!64!16!32!16 ! number of contour points
    fpm(10)=0
    ! fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    ! fpm(18)=100
    ! fpm(42)=0 ! double (0) or single (1) precision

    ! fpm(45)=4!8!4!8!4 ! precision bicgstab
    ! fpm(46)=1000 ! number ofiterations

    ! fpm(6)=0
    ! fpm(3)=5.3!6!7
    fpm(4)=50
    



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))

    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N,1))

    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    com=.false.
    
    !! bicgstab-rci     
    ! allocate(bwork1(N,7*M0))
    ! allocate(bwork2(M0,4))   

    ! allocate(bwork1_temp(N,M0))


    allocate(work_temp1(Nnn,M0))
    allocate(X_extended(Nnn,M0))
    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_hrci(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emin,Emax,M0,E,X,mode,res,info)
        
        select case(ijob)
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

            id=fpm(33) !! id of factorization (for fpm(10) flag) 

            saz(:,id)=Ze*sb-sa
                    
            !!!! Factorize

            PHASE=12 !include the symbolic factorization
            psaz(:,id)=saz(:,id) ! save preconditioner
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


            if (infoloc2/=0) then
                info=-2
            end if
            
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            id=fpm(33)

            PHASE=33
            IPARM(12,id)=0 ! normal solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            ! if (infoloc2/=0) then
            !     info=-2
            !     return
            !  end if


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        case(21) !!solve the linear system (ZeB-A)^H x=zwork(1:N,1:fpm(23)) result in to zwork
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            
            id=fpm(33)

            PHASE=33
            IPARM(12,id)=1 ! transpose conjugate solve
            IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)

            if (infoloc2/=0) then
                info=-2
                return
             end if
        

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication A*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)
            
            !!!!

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sa(1),jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)




            ! ! !!!!!!!!!!!!!!! Vx !!!!!!!!!!!!!!!!!
            ! ! call ZSYMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! call ZHEMM('L','U',N,fpm(25),(1.0d0,0.0d0),Vx(1,1),N,X(1,fpm(24)),N,(0.0d0,0.0d0),work_temp1(1,1),N)
            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+work_temp1(1:N,fpm(24):fpm(24)+fpm(25)-1)
            ! work(:,fpm(24):fpm(24)+fpm(25)-1)=work(:,fpm(24):fpm(24)+fpm(25)-1)+Qx(1:N,1:M0)





            !!! compute VxY_band !!!!
            print *,'compute VxY_band'

            !!! X should be extended to satisfy PBC
            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)
            
            do i=1,Nnn_edge
                X_extended(N+(i-1)*3+1,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+2,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+3,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            enddo
            do i=1,Nnn_face
                X_extended(N+Nnn_edge*3+i,1:fpm(25))=X(Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            enddo

            ! !!!!!!!!!!!
            ! !!!! for 3D silicon rhombohedron unit-cell
            ! !!!!!!!!!!!
            ! X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)

            ! do i=1,Nnn_face
            !     X_extended(N+i,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_edge
            !     X_extended(N+Nnn_face+(i-1)*2+1,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+(i-1)*2+2,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_vertex2
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,5
            !     X_extended(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))=X(N+Nnn_face+Nnn_edge+Nnn_vertex2+1,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo
                
            

            ! call mkl_zcsrmm('N',Ne*Nquadrature,fpm(25),Nnn,(1.0d0,0.0d0),matdescra,NnToNg_pbc*(1.0d0,0.0d0),NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
            ! ,X_extended,Nnn,(0.0d0,0.0d0),X_g,Ne*Nquadrature)

            ! work_temp1=ZZERO
            ! ! call compute_VxY_band(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! call compute_VxY_band_temp(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,sa00,sa0,isa0,jsa0,psi_point_g_cluster_tensor*ZONE,X_g,work_temp1)
            ! ! call compute_VxY_band_real(Nnn,Ne,Nquadrature,Nstates,Nl,lc,k_vector,fpm(25),Nbc2,BC2,dble(A00),dble(sa0),isa0,jsa0,dble(psi_g),dble(X_g),work_temp1)

            ! call compute_VxY2_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
            ! call compute_VxY3_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
            ! call compute_VxY3_2_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
            call compute_VxY4_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
            ! call compute_VxY4_band_silicon(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
            ! call compute_VxY4_2_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(25),Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)

            print *,'VxY_band finish'


            !!!!! fold back to the PBC mesh
            ! work_temp1(1:(Nnn-N),1:fpm(25))=work_temp1(1:(Nnn-N),1:fpm(25))+work_temp1(N+1:Nnn,1:fpm(25))


            
            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            do i=1,Nnn_edge
                work_temp1(i,1:fpm(25))=work_temp1(i,1:fpm(25))+work_temp1(N+(i-1)*3+1,1:fpm(25))+work_temp1(N+(i-1)*3+2,1:fpm(25))+work_temp1(N+(i-1)*3+3,1:fpm(25))
            enddo
            do i=1,Nnn_face
                work_temp1(Nnn_edge+i,1:fpm(25))=work_temp1(Nnn_edge+i,1:fpm(25))+work_temp1(N+Nnn_edge*3+i,1:fpm(25))
            enddo
            
            ! !!!!!!!!!!!
            ! !!!! for 3D silicon rhombohedron unit-cell
            ! !!!!!!!!!!!
            ! ! work_temp1=ZZERO
            ! do i=1,Nnn_face
            !     work_temp1(i,1:fpm(25))=work_temp1(i,1:fpm(25))+work_temp1(N+i,1:fpm(25))
            ! enddo
            ! do i=1,Nnn_edge
            !     work_temp1(Nnn_face+i,1:fpm(25))=work_temp1(Nnn_face+i,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+1,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+2,1:fpm(25))
            ! enddo
            ! do i=1,Nnn_vertex2
            !     work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))
            ! enddo
            ! do i=1,5
            !     work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))
            ! enddo


        



            work(1:N,fpm(24):fpm(24)+fpm(25)-1)=work(1:N,fpm(24):fpm(24)+fpm(25)-1)+work_temp1(1:N,1:fpm(25))



        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(40) !! perform multiplication B*x(1:N,fpm(24):fpm(24)+fpm(25)-1) result in work(1:N,fpm(24)+fpm(25)-1)

            call mkl_zcsrmm('N',N,fpm(25),N,(1.0d0,0.0d0),matdescra,sb,jsa,isa(1),isa(2),X(1,fpm(24)),N,(0.0d0,0.0d0),work(1,fpm(24)),N)

        end select
    end do






    !!!! matrix
    deallocate(matdescra)
    deallocate(matdescrb)
    ! deallocate(isa0,jsa0,sa0,sb0)
    ! deallocate(isa0_pntrb,isa0_pntre)
    ! deallocate(isa1,jsa1,sa1,sb1)
    ! deallocate(isah,jsah,sah,sbh)
    ! deallocate(isah_pntrb,isah_pntre)




    ! !!!! FEAST
    ! deallocate(ipivloc)
    ! deallocate(zAq)
    ! deallocate(zBq)
    ! deallocate(work)
    ! deallocate(zwork)
    ! deallocate(zaux)
    ! deallocate(saz)
    ! deallocate(psaz)
    ! deallocate(saztemp)
    ! ! deallocate(work_temp0)
    ! deallocate(work_temp1)
    ! ! deallocate(sazh)
    ! ! deallocate(saz1)
    ! ! deallocate(saz1_temp)
    ! deallocate(pt)
    ! deallocate(iparm)
    ! deallocate(pt2)
    ! deallocate(iparm2)
    ! deallocate(pt3)
    ! deallocate(iparm3)
    ! deallocate(nres)
    ! deallocate(bwork1)
    ! deallocate(bwork2)   
    ! deallocate(bwork1_temp)
    ! ! deallocate(bwork2_temp)
  
  
  
  
  end subroutine zfeast_hrci_HartreeFock2_band



















subroutine zfeast_srcinev_GW_band_test(UPLO,N,sa,sb,isa,jsa,v_bare,psi_g,point_g,Nnn,Nnn_vertex,Nnn_vertex2,Nnn_edge,Nnn_face,Nee,Nquadrature,Nlocal,Nstates,Nbc2,BC2,Nl,lc,k_vector,isa0,jsa0,fpm,Emid,r,M0,E,X,mode,res,info)
    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    complex(kind=(kind(1.0d0))),dimension(:,:,:),intent(in) :: v_bare
    double precision,dimension(:,:,:),intent(in) :: psi_g
    double precision,dimension(:,:),intent(in) :: point_g
    integer,intent(in) :: Nnn,Nee,Nquadrature,Nlocal,Nstates,Nbc2,Nnn_vertex,Nnn_edge,Nnn_face,Nnn_vertex2
    integer,dimension(:),intent(in) :: BC2
    integer,dimension(:),intent(in) :: Nl
    double precision,dimension(:,:),intent(in) :: lc
    double precision,dimension(:),intent(in) :: k_vector
    integer,dimension(:),intent(in) :: isa0,jsa0
    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=(kind(1.0d0))),dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    ! character(len=1),intent(in) :: UPLO
    ! integer,intent(in) :: N
    ! integer,dimension(*),intent(in) :: isa
    ! double precision,dimension(*),intent(in) :: sa,sb
    ! integer,dimension(*),intent(in) :: jsa
    ! integer,dimension(*),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    ! complex(kind=(kind(1.0d0))),intent(in) :: Emid
    ! double precision,intent(in) :: r
    ! integer,intent(in) :: M0
    ! complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
    ! complex(kind=kind(1.0d0)),dimension(N0,*),intent(inout) :: X
    ! integer,intent(inout) :: mode
    ! double precision,dimension(*),intent(inout)  :: res
    ! integer,intent(inout) :: info





    double precision :: epsout 
    integer :: loop

    


    integer :: i,j,k,i_lambda
    integer :: nnz

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_extended
    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1_extended
    integer :: ijob2,j1,j2,infoloc3
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=isa(N+1)-1




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=12!16!12!32!16!128!64!16!32!16 ! number of contour points
    fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    fpm(18)=30
    fpm(42)=0 ! double (0) or single (1) precision

    fpm(45)=2!4!8!4 ! precision bicgstab
    fpm(46)=1000 ! number ofiterations


    ! fpm(3)=4  !Stopping convergence criteria
    fpm(4)=50
    fpm(5)=1 !initial guess
    fpm(6)=0  !Convergence criteria: 0 is trace, 1 is res

    ! fpm(18)=50

    



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N0,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,2*M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))


    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(N,7*M0))
    allocate(bwork2(M0,4))   


    allocate(bwork1_extended(Nnn,M0))
    allocate(bwork1_temp(Nnn,M0))




    allocate(work_temp1(Nnn,M0))
    allocate(X_extended(Nnn,M0))



    ! allocate(bwork0_temp(N0,M0))
    ! allocate(bwork1_temp(N1,M0))
    ! allocate(bwork2_temp(N1,M0))
    


    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N0,1))

    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_srcinev(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        select case(ijob)
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

    id=fpm(33) !! id of factorization (for fpm(10) flag) 

    saz(:,id)=Ze*sb-sa
            
    !!!! Factorize

    PHASE=12 !include the symbolic factorization
    psaz(:,id)=saz(:,id) ! save preconditioner
    call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


    ! saz1(:,id)=Ze*sb1-sa1
    
    ! call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

    if (infoloc2/=0) then
        info=-2
    end if
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            id=fpm(33)

        ! !!!! direct solver 
        ! PHASE=33 ! solve
        ! call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,saz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)



        !!!! iterative bicgstab solver
        lintargeterror=10d0**(-fpm(45))
        linloops=fpm(46)
        nres=1.0d0 ! max rhs norm
        zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
        !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!! RCI bicgstab using ZeI-A as preconditoner
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
    ijob2=-1
    do while (ijob2/=0)
    call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

    select case(ijob2)

        case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
        !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

            !!!! direct solver 
            PHASE=33 ! solve
            IPARM(6,:)=0 ! solution and rhs are separated
            call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
    
    
        case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)


            call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))


            !!!!!!!!!!!!!!! Sigma_x !!!!!!!!!!!!!!!!!

            !!! bwork1 should be extended to satisfy PBC
            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            bwork1_extended(1:N,1:fpm(23))=bwork1(1:N,j2:j2+fpm(23)-1)
            ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)
            
            do i=1,Nnn_edge
                bwork1_extended(N+(i-1)*3+1,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
                bwork1_extended(N+(i-1)*3+2,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
                bwork1_extended(N+(i-1)*3+3,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
            enddo
            do i=1,Nnn_face
                bwork1_extended(N+Nnn_edge*3+i,1:fpm(23))=bwork1(Nnn_edge+i,j2:j2+fpm(23)-1)
            enddo

            call compute_VxY4_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(23),Nbc2,BC2,Nl,lc,k_vector,v_bare,point_pbc_g,psi_g,isa0,jsa0,bwork1_extended,bwork1_temp)

            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            do i=1,Nnn_edge
                bwork1_temp(i,:)=bwork1_temp(i,:)+bwork1_temp(N+(i-1)*3+1,:)+bwork1_temp(N+(i-1)*3+2,:)+bwork1_temp(N+(i-1)*3+3,:)
            enddo
            do i=1,Nnn_face
                bwork1_temp(Nnn_edge+i,:)=bwork1_temp(Nnn_edge+i,:)+bwork1_temp(N+Nnn_edge*3+i,:)
            enddo

            bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp(1:N,1:fpm(23))


    
        end select
    end do
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


        
        
    call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

    fpm(60)=fpm(60)+linloops
    if (com) then
    write(fout,'(A)',advance='no') '  #it  '
    write(fout,'(I4)',advance='no') linloops
    write(fout,'(A)',advance='no') '; res min='
    write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
    write(fout,'(A)',advance='no') '; res max='
    write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
    write(fout,*)
    endif

        
        
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(33) !! compute norm at Ze  ||T(Ze)||
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!! Add the contribution of the energy to the matrix (Ae<=EI-A)

        saztemp(:)=Ze*sb-sa

        Ze=0.0d0
        do i=1,N
            do k=isa(i),isa(i+1)-1
                ! if (ujsa0(ii)==i) then
                    Ze=Ze+abs(saztemp(k))**2
                ! else
                !     Ze=Ze+2*abs(saztemp(ii))**2
                ! end if
            enddo
        end do
        Ze=sqrt(Ze)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication
            
            !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)



            !!! X should be extended to satisfy PBC
            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)
            
            do i=1,Nnn_edge
                X_extended(N+(i-1)*3+1,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+2,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+3,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            enddo
            do i=1,Nnn_face
                X_extended(N+Nnn_edge*3+i,1:fpm(25))=X(Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            enddo

            ! !!!!!!!!!!!
            ! !!!! for 3D silicon rhombohedron unit-cell
            ! !!!!!!!!!!!
            ! X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)

            ! do i=1,Nnn_face
            !     X_extended(N+i,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_edge
            !     X_extended(N+Nnn_face+(i-1)*2+1,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+(i-1)*2+2,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_vertex2
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,5
            !     X_extended(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))=X(N+Nnn_face+Nnn_edge+Nnn_vertex2+1,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo











            
            !!!!
            do i_lambda=1,fpm(23)

                print *,E(i_lambda),res(i_lambda)

                saztemp(:)=E(i_lambda)*sb-sa

                call mkl_zcsrmm('N',N,1,N,(-1.0d0,0.0d0),matdescra,saztemp,jsa,isa(1),isa(2),X(1,i_lambda),N,(0.0d0,0.0d0),work(1,i_lambda),N)



                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                !!!!!!!!!!!!! Sigma_x !!!!!!!!!!!!
                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                ! call compute_VxY4_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,1,Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
                call compute_VxY4_band_vector(Nee,Nquadrature,Nnn,Nlocal,Nstates,1,Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended(:,i_lambda),work_temp1(:,i_lambda))


                !!!!!!!!!!!
                !!!! for 1D and 2D graphene
                !!!!!!!!!!!
                do i=1,Nnn_edge
                    work_temp1(i,i_lambda)=work_temp1(i,i_lambda)+work_temp1(N+(i-1)*3+1,i_lambda)+work_temp1(N+(i-1)*3+2,i_lambda)+work_temp1(N+(i-1)*3+3,i_lambda)
                enddo
                do i=1,Nnn_face
                    work_temp1(Nnn_edge+i,i_lambda)=work_temp1(Nnn_edge+i,i_lambda)+work_temp1(N+Nnn_edge*3+i,i_lambda)
                enddo
                
                ! !!!!!!!!!!!
                ! !!!! for 3D silicon rhombohedron unit-cell
                ! !!!!!!!!!!!
                ! ! work_temp1=ZZERO
                ! do i=1,Nnn_face
                !     work_temp1(i,1:fpm(25))=work_temp1(i,1:fpm(25))+work_temp1(N+i,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_edge
                !     work_temp1(Nnn_face+i,1:fpm(25))=work_temp1(Nnn_face+i,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+1,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+2,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_vertex2
                !     work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))
                ! enddo
                ! do i=1,5
                !     work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))
                ! enddo


            



                work(1:N,i_lambda)=work(1:N,i_lambda)+work_temp1(1:N,i_lambda)

            end do
        end select
    end do





    




  end subroutine zfeast_srcinev_GW_band_test






  subroutine zfeast_grcinev_GW_band(UPLO,N,sa,sb,isa,jsa&
    ,v_bare,psi_i_g,point_pbc_g&
    ,Nnn,Nnn_vertex,Nnn_vertex2,Nnn_edge,Nnn_face,Nee,Nquadrature,Nlocal,Nstates,Nbc2,BC2,Nl,lc,k_vector,isa0,jsa0&
    ,Nempty,psi_g_GW_Rn,NNmatrix_temp005_Rn,E_GW,casida_omega& !!! GW related
    ,fpm,Emid,r,M0,E,X,mode,res,info)

    character(len=1),intent(in) :: UPLO
    integer,intent(in) :: N
    integer,dimension(:),intent(in) :: isa
    integer,dimension(:),intent(in) :: jsa
    complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: sa,sb
    complex(kind=(kind(1.0d0))),dimension(:,:,:),intent(in) :: v_bare
    double precision,dimension(:,:,:),intent(in) :: psi_i_g
    double precision,dimension(:,:),intent(in) :: point_pbc_g
    integer,intent(in) :: Nnn,Nee,Nquadrature,Nlocal,Nstates,Nbc2,Nnn_vertex,Nnn_edge,Nnn_face,Nnn_vertex2
    integer,dimension(:),intent(in) :: BC2
    integer,dimension(:),intent(in) :: Nl
    double precision,dimension(:,:),intent(in) :: lc
    double precision,dimension(:),intent(in) :: k_vector
    integer,dimension(:),intent(in) :: isa0,jsa0

    !!! GW related
    integer,intent(in) :: Nempty
    double precision,dimension(:,:,:),intent(in) :: psi_g_GW_Rn
    complex(kind=(kind(1.0d0))),dimension(:,:,:),intent(in) :: NNmatrix_temp005_Rn
    double precision,dimension(:),intent(in) :: E_GW
    double precision,dimension(:),intent(in) :: casida_omega


    integer,dimension(:),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    complex(kind=(kind(1.0d0))),intent(in) :: Emid
    double precision,intent(in) :: r
    integer,intent(in) :: M0
    complex(kind=(kind(1.0d0))),dimension(:),intent(inout)  :: E
    complex(kind=(kind(1.0d0))),dimension(N,*),intent(inout) :: X
    integer,intent(inout) :: mode
    double precision,dimension(:),intent(inout)  :: res
    integer,intent(inout) :: info


    ! character(len=1),intent(in) :: UPLO
    ! integer,intent(in) :: N
    ! integer,dimension(*),intent(in) :: isa
    ! double precision,dimension(*),intent(in) :: sa,sb
    ! integer,dimension(*),intent(in) :: jsa
    ! integer,dimension(*),intent(inout) :: fpm
    ! double precision,intent(in) :: epsout 
    ! integer,intent(in) :: loop
    ! complex(kind=(kind(1.0d0))),intent(in) :: Emid
    ! double precision,intent(in) :: r
    ! integer,intent(in) :: M0
    ! complex(kind=kind(1.0d0)),dimension(*),intent(inout)  :: E
    ! complex(kind=kind(1.0d0)),dimension(N0,*),intent(inout) :: X
    ! integer,intent(inout) :: mode
    ! double precision,dimension(*),intent(inout)  :: res
    ! integer,intent(inout) :: info





    double precision :: epsout 
    integer :: loop

    


    integer :: i,j,k,i_lambda
    integer :: nnz

    ! integer,dimension(:),allocatable :: isa0,jsa0,isa1,jsa1,isah,jsah,isa0_pntrb,isa0_pntre,isah_pntrb,isah_pntre
    ! double precision,dimension(:), allocatable :: sa0,sb0,sa1,sb1,sah,sbh
    ! integer :: nnz0,nnz1,nnzh

    !!! RCI
    integer :: id,ijob,infoloc2,infoloc1,nfact
    complex(kind=kind(1.0d0)) :: Ze
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zwork,work,zBq,zAq,work_temp0,work_temp1,work_temp2
    complex(kind=(kind(1.0d0))), dimension(:,:),allocatable ::zaux
    integer ,dimension(:,:),allocatable :: ipivloc
    double precision,external :: zlange

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: saz,psaz
    complex(kind=(kind(1.0d0))),dimension(:),allocatable :: saztemp!,sazh,saz1_temp

    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_extended
    complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: X_g
    
    
    !!!!!!!! pardiso
    integer(8),dimension(:,:),allocatable :: pt,pt2
    integer,dimension(:,:),allocatable :: iparm,iparm2
    integer(8),dimension(:),allocatable :: pt3
    integer,dimension(:),allocatable :: iparm3
    integer :: mtype
    integer :: MAXFCT,MNUM,PHASE,MSGLVL
    integer :: idum

    !!!!!!! iterative solver
    !!!! for bicgstab
    logical :: comb,com
    double precision, dimension(:),allocatable::nres,norm
    integer :: linloops
    double precision :: lintargeterror
    integer(8)  :: fout
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1,bwork2,bwork1_temp,bwork2_temp,bwork0_temp
    complex(kind=kind(1.0d0)),dimension(:,:),allocatable :: bwork1_extended
    integer :: ijob2,j1,j2,infoloc3,jj1,jj2
    
    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra

    allocate(character(len=1) :: matdescra(6))
    allocate(character(len=1) :: matdescrb(6))

    matdescra=(/'G','X','X','F','X','X'/)
    matdescrb=(/'S','L','N','F','X','X'/)


    nnz=isa(N+1)-1




    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! CALL NFEAST
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    
    !!!!!!!!!!!!  FEAST
    call feastinit(fpm)
    fpm(1)=1 ! change from default (printing info on screen)
    fpm(8)=12!32!16!128!64!16!32!16 ! number of contour points
    fpm(15)=1 !! 1 needed for synev
    fpm(16)=1 !! Trapezoidal
    fpm(42)=0 ! double (0) or single (1) precision

    fpm(45)=3!2!4!8!4 ! precision bicgstab
    fpm(46)=1000 ! number ofiterations


    fpm(3)=4  !Stopping convergence criteria
    fpm(4)=50
    fpm(5)=1 !initial guess
    fpm(6)=0  !Convergence criteria: 0 is trace, 1 is res

    ! fpm(18)=50

    



    ! !! feast output  
    ! allocate(E(1:M0))     ! Eigenvalue
    ! allocate(X(1:N0,1:M0)) ! Eigenvectors
    ! allocate(res(1:M0))   ! Residual
    
    
    !!!  store factorization
    nfact=1
    if (fpm(10)==1) nfact=fpm(8) 
    allocate(ipivloc(N,nfact))


    !! RCI work-array
    allocate(zAq(M0,M0))
    allocate(zBq(M0,M0))
    allocate(work(N,M0))
    allocate(zwork(N,2*M0))
    
    
    allocate(zaux(N,M0))


    allocate(saz(nnz,nfact))
    allocate(psaz(nnz,nfact))
    allocate(saztemp(nnz))


    ! allocate(sazh(nnzh))
    ! allocate(saz1(nnz1,nfact))
    ! allocate(saz1_temp(nnz1))
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!  pardiso initialization
    !!!!!!!!  use same factorization for (normal+transpose solve)  
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    MAXFCT=1 
    MNUM=1
    MTYPE=3      ! complex and structurely symmetric
    allocate(pt(64,nfact))
    allocate(iparm(64,nfact))
    allocate(pt2(64,nfact))
    allocate(iparm2(64,nfact))
    do i=1,nfact !! multiple factorization
        pt(:,i)=0
        pt2(:,i)=0
        call pardisoinit(PT(1,i),MTYPE,IPARM(1,i))
        call pardisoinit(PT2(1,i),MTYPE,IPARM2(1,i))
    end do
    allocate(pt3(64))
    allocate(iparm3(64))
    pt3=0
    call pardisoinit(PT3(1),MTYPE,IPARM3(1))
    !IPARM(2,:)=3 ! parallel omp nested dissection (sensible to #threads- no consistency- same runs with different results)
    !IPARM(4)=11 !CGS solver
    IPARM(25,:)=1 ! parallel omp rhs solve
    IPARM(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM2(25,:)=1 ! parallel omp rhs solve
    IPARM2(11,:)=0 ! disable scaling (taking care by feast fpm(41))
    IPARM3(25)=1 ! parallel omp rhs solve
    IPARM3(11)=0 ! disable scaling (taking care by feast fpm(41))
    !!!!!!!!!!!!
    if (fpm(64)==1) then
        do i=1,64
            if (fpm(64+i)/=-111) iparm(i,:)=fpm(64+i)
        enddo
    endif
    !!!!!!!!!!!!
    IPARM(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM2(6,:)=1 ! solution and rhs are input/output, attention zaux is always used
    IPARM3(6)=1 ! solution and rhs are input/output, attention zaux is always used
    MSGLVL=0!0 !0- no output, 1- output
    !PHASE=11 ! symbolic factorization (do it only once)
    
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !! for bicgstab
    allocate(nres(M0))
    comb=.false.
    linloops=10000
    com=.false. !default
    if (fpm(1)/=0) com=.true.
    if (fpm(1)<0) then
        fout=abs(fpm(1))+200!fpm(60) !!file id name
    else
        fout=6 !screen
    endif
    
    com=.false.
    
    !! bicgstab-rci     
    allocate(bwork1(N,7*M0))
    allocate(bwork2(M0,4))   


    allocate(bwork1_extended(Nnn,M0))
    allocate(bwork1_temp(Nnn,M0))




    allocate(work_temp1(Nnn,M0))
    allocate(X_extended(Nnn,M0))



    ! allocate(bwork0_temp(N0,M0))
    
    ! allocate(bwork2_temp(N1,M0))
    


    ! allocate(work_temp0(N1,1))
    ! allocate(work_temp1(N1,1))
    ! allocate(work_temp2(N0,1))

    
    
    ijob=-1 ! initialization 
    do while (ijob/=0)
        call zfeast_grcinev(ijob,N,Ze,work,zwork,zAq,zBq,fpm,epsout,loop,Emid,r,M0,E,X,mode,res,info)
        
        select case(ijob)
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(10) !! !! form T(Ze) and factorize preconditioner -- T(Ze)=ZeS-H-Sigma(ze) == Az, or Ac
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      

    id=fpm(33) !! id of factorization (for fpm(10) flag) 

    saz(:,id)=Ze*sb-sa
            
    !!!! Factorize

    PHASE=12 !include the symbolic factorization
    psaz(:,id)=saz(:,id) ! save preconditioner
    call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)


    ! saz1(:,id)=Ze*sb1-sa1
    
    ! call PARDISO(PT2(1,id),MAXFCT,MNUM,MTYPE,PHASE,N1,saz1(1,id),isa1,jsa1,idum,fpm(23),IPARM2(1,id),MSGLVL,bwork1_temp(1,1),bwork2_temp(1,1),infoloc3)

    if (infoloc2/=0) then
        info=-2
    end if
            
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        case(11) !!solve the linear system  T(Ze)x=workc(1:N,1:fpm(23)) result in to workc
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            id=fpm(33)

        ! !!!! direct solver 
        ! PHASE=33 ! solve
        ! call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,saz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,zwork,zaux,infoloc2)



        !!!! iterative bicgstab solver
            lintargeterror=10d0**(-fpm(45))
            linloops=fpm(46)
            nres=1.0d0 ! max rhs norm
            zaux(1:N,1:fpm(23))=(0.0d0,0.0d0) !! initial guess
            !call zbicgstab(fpm(44),'U','N',saz(1,id),uisa,ujsa,N,fpm(23),zwork,zaux,nres,linloops,lintargeterror,comb,infoloc2)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!! RCI bicgstab using ZeI-A as preconditoner
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!         
        ijob2=-1
        do while (ijob2/=0)
        call zbicgstab_rci(ijob2,N,fpm(23),zwork,zaux,bwork1,bwork2,j1,j2,nres,linloops,lintargeterror,comb,infoloc2) 

        select case(ijob2)

            case(1) !!solve M0 rhs with preconditioner if any M*work(:,j1:j1+M0-1)=work(:,j2:j2+M0-1) result in work(:,j1:)
            !! j2 can be used or not,  since  work(:,j2:j2+M0-1)=work(:,j1:j1+M0-1) as input

                !!!! direct solver 
                PHASE=33 ! solve
                IPARM(6,:)=0 ! solution and rhs are separated
                call PARDISO(PT(1,id),MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1,id),isa,jsa,idum,fpm(23),IPARM(1,id),MSGLVL,bwork1(1,j2),bwork1(1,j1),infoloc3)
        
        
            case(2) !! mat-vec M0 rhs      work(:,j2:)<=A*work(:,j1:)


                call wzcsrmm('U','N',N,N,fpm(23),(1.0d0,0.0d0),saz(1,id),isa,jsa,bwork1(1,j1),(0.0d0,0.0d0),bwork1(1,j2))


                !!!!!!!!!!!!!!! Sigma_x !!!!!!!!!!!!!!!!!

                !!! bwork1 should be extended to satisfy PBC
                !!!!!!!!!!!
                !!!! for 1D and 2D graphene
                !!!!!!!!!!!
                bwork1_extended(1:N,1:fpm(23))=bwork1(1:N,j2:j2+fpm(23)-1)
                ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)
                
                do i=1,Nnn_edge
                    bwork1_extended(N+(i-1)*3+1,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
                    bwork1_extended(N+(i-1)*3+2,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
                    bwork1_extended(N+(i-1)*3+3,1:fpm(23))=bwork1(i,j2:j2+fpm(23)-1)
                enddo
                do i=1,Nnn_face
                    bwork1_extended(N+Nnn_edge*3+i,1:fpm(23))=bwork1(Nnn_edge+i,j2:j2+fpm(23)-1)
                enddo

                call compute_VxY4_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,fpm(23),Nbc2,BC2,Nl,lc,k_vector,v_bare,point_pbc_g,psi_i_g,isa0,jsa0,bwork1_extended,bwork1_temp)

                !!!!!!!!!!!
                !!!! for 1D and 2D graphene
                !!!!!!!!!!!
                do i=1,Nnn_edge
                    bwork1_temp(i,:)=bwork1_temp(i,:)+bwork1_temp(N+(i-1)*3+1,:)+bwork1_temp(N+(i-1)*3+2,:)+bwork1_temp(N+(i-1)*3+3,:)
                enddo
                do i=1,Nnn_face
                    bwork1_temp(Nnn_edge+i,:)=bwork1_temp(Nnn_edge+i,:)+bwork1_temp(N+Nnn_edge*3+i,:)
                enddo

                bwork1(:,j2:j2+fpm(23)-1)=bwork1(:,j2:j2+fpm(23)-1)+bwork1_temp(1:N,1:fpm(23))


        
            end select
        end do
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


            
            
        call ZCOPY( N*fpm(23), zaux, 1, zwork, 1 )

        fpm(60)=fpm(60)+linloops
        if (com) then
        write(fout,'(A)',advance='no') '  #it  '
        write(fout,'(I4)',advance='no') linloops
        write(fout,'(A)',advance='no') '; res min='
        write(fout,'(ES25.16)',advance='no') minval(nres(1:fpm(23)))
        write(fout,'(A)',advance='no') '; res max='
        write(fout,'(ES25.16)',advance='no') maxval(nres(1:fpm(23)))
        write(fout,*)
        endif

        
        
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(33) !! compute norm at Ze  ||T(Ze)||
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!! Add the contribution of the energy to the matrix (Ae<=EI-A)

        saztemp(:)=Ze*sb-sa

        Ze=0.0d0
        do i=1,N
            do k=isa(i),isa(i+1)-1
                ! if (ujsa0(ii)==i) then
                    Ze=Ze+abs(saztemp(k))**2
                ! else
                !     Ze=Ze+2*abs(saztemp(ii))**2
                ! end if
            enddo
        end do
        Ze=sqrt(Ze)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
        case(30) !! perform multiplication
            
            !!form T(lambda(i)) and multiply by x(1:N,i) result in work(1:N,i)



            !!! X should be extended to satisfy PBC
            !!!!!!!!!!!
            !!!! for 1D and 2D graphene
            !!!!!!!!!!!
            X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)
            ! X_extended(N+1:Nnn,1:fpm(25))=X(1:(Nnn-N),fpm(24):fpm(24)+fpm(25)-1)
            
            do i=1,Nnn_edge
                X_extended(N+(i-1)*3+1,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+2,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
                X_extended(N+(i-1)*3+3,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            enddo
            do i=1,Nnn_face
                X_extended(N+Nnn_edge*3+i,1:fpm(25))=X(Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            enddo

            ! !!!!!!!!!!!
            ! !!!! for 3D silicon rhombohedron unit-cell
            ! !!!!!!!!!!!
            ! X_extended(1:N,1:fpm(25))=X(1:N,fpm(24):fpm(24)+fpm(25)-1)

            ! do i=1,Nnn_face
            !     X_extended(N+i,1:fpm(25))=X(i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_edge
            !     X_extended(N+Nnn_face+(i-1)*2+1,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+(i-1)*2+2,1:fpm(25))=X(N+Nnn_face+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,Nnn_vertex2
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            !     X_extended(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))=X(N+Nnn_face+Nnn_edge+i,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo

            ! do i=1,5
            !     X_extended(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))=X(N+Nnn_face+Nnn_edge+Nnn_vertex2+1,fpm(24):fpm(24)+fpm(25)-1)
            ! enddo











            
            !!!!
            do i_lambda=1,fpm(23)

                print *,E(i_lambda),res(i_lambda)

                saztemp(:)=E(i_lambda)*sb-sa

                call mkl_zcsrmm('N',N,1,N,(-1.0d0,0.0d0),matdescra,saztemp,jsa,isa(1),isa(2),X(1,i_lambda),N,(0.0d0,0.0d0),work(1,i_lambda),N)




                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                !!!!!!!!!!!!! Sigma_x !!!!!!!!!!!!
                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                print *, '** compute Sigma_x*Y'

                ! call compute_VxY4_band(Nee,Nquadrature,Nnn,Nlocal,Nstates,1,Nbc2,BC2,Nl,lc,k_vector,v_bare,point_g,psi_g,isa0,jsa0,X_extended,work_temp1)
                call compute_VxY4_band_vector(Nee,Nquadrature,Nnn,Nlocal,Nstates,1,Nbc2,BC2,Nl,lc,k_vector,v_bare,point_pbc_g,psi_i_g,isa0,jsa0,X_extended(:,i_lambda),work_temp1(:,i_lambda))

                !!!!!!!!!!!
                !!!! for 1D and 2D graphene
                !!!!!!!!!!!
                do i=1,Nnn_edge
                    work_temp1(i,i_lambda)=work_temp1(i,i_lambda)+work_temp1(N+(i-1)*3+1,i_lambda)+work_temp1(N+(i-1)*3+2,i_lambda)+work_temp1(N+(i-1)*3+3,i_lambda)
                enddo
                do i=1,Nnn_face
                    work_temp1(Nnn_edge+i,i_lambda)=work_temp1(Nnn_edge+i,i_lambda)+work_temp1(N+Nnn_edge*3+i,i_lambda)
                enddo
                
                ! !!!!!!!!!!!
                ! !!!! for 3D silicon rhombohedron unit-cell
                ! !!!!!!!!!!!
                ! ! work_temp1=ZZERO
                ! do i=1,Nnn_face
                !     work_temp1(i,1:fpm(25))=work_temp1(i,1:fpm(25))+work_temp1(N+i,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_edge
                !     work_temp1(Nnn_face+i,1:fpm(25))=work_temp1(Nnn_face+i,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+1,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+2,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_vertex2
                !     work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))
                ! enddo
                ! do i=1,5
                !     work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))
                ! enddo

                work(1:N,i_lambda)=work(1:N,i_lambda)+work_temp1(1:N,i_lambda)



                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                !!!!!!!!!!!!! Sigma_c !!!!!!!!!!!! Nempty,psi_g_GW_Rn,NNmatrix_temp13_Rn,E_GW,casida_omega
                !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

                print *, '** compute Sigma_c*Y'

                call compute_gw_casida_SigmacY(Nnn,Nee,Nquadrature,Nstates,Nempty,Nl,lc,k_vector,point_pbc_g,psi_g_GW_Rn,NNmatrix_temp005_Rn,E_GW,casida_omega,X_extended(:,i_lambda),E(i_lambda),work_temp1(:,i_lambda))

                !!!!!!!!!!!
                !!!! for 1D and 2D graphene
                !!!!!!!!!!!
                do i=1,Nnn_edge
                    work_temp1(i,i_lambda)=work_temp1(i,i_lambda)+work_temp1(N+(i-1)*3+1,i_lambda)+work_temp1(N+(i-1)*3+2,i_lambda)+work_temp1(N+(i-1)*3+3,i_lambda)
                enddo
                do i=1,Nnn_face
                    work_temp1(Nnn_edge+i,i_lambda)=work_temp1(Nnn_edge+i,i_lambda)+work_temp1(N+Nnn_edge*3+i,i_lambda)
                enddo
                
                ! !!!!!!!!!!!
                ! !!!! for 3D silicon rhombohedron unit-cell
                ! !!!!!!!!!!!
                ! ! work_temp1=ZZERO
                ! do i=1,Nnn_face
                !     work_temp1(i,1:fpm(25))=work_temp1(i,1:fpm(25))+work_temp1(N+i,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_edge
                !     work_temp1(Nnn_face+i,1:fpm(25))=work_temp1(Nnn_face+i,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+1,1:fpm(25))+work_temp1(N+Nnn_face+(i-1)*2+2,1:fpm(25))
                ! enddo
                ! do i=1,Nnn_vertex2
                !     work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+i,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+2,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+(i-1)*3+3,1:fpm(25))
                ! enddo
                ! do i=1,5
                !     work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))=work_temp1(Nnn_face+Nnn_edge+Nnn_vertex2+1,1:fpm(25))+work_temp1(N+Nnn_face+Nnn_edge*2+Nnn_vertex2*3+i,1:fpm(25))
                ! enddo

                work(1:N,i_lambda)=work(1:N,i_lambda)+work_temp1(1:N,i_lambda)





            end do
        end select
    end do





    




  end subroutine zfeast_grcinev_GW_band































































!   subroutine convert_matrix_to_pbc(N,A,IA,JA,N1,N2,A_prime,IA_prime,JA_prime)
!     integer,intent(in) :: N,N1,N2
!     double precision,dimension(:),intent(in) :: A
!     integer,dimension(:),intent(in) :: IA,JA
!     double precision,dimension(:),allocatable,intent(inout) :: A_prime
!     integer,dimension(:),allocatable,intent(inout) :: IA_prime,JA_prime

!     integer :: i,j,k





!   end subroutine convert_matrix_to_pbc











    subroutine GreenFunction_Projection(Ze,Nn,nnz,Nnn,H,S,IA,JA,H_unitcell)

        complex(kind=(kind(1.0d0))),intent(in) :: Ze
        integer,intent(in) :: Nn,nnz,Nnn
        double precision,dimension(nnz),intent(in) :: H,S
        integer,dimension(Nn+1),intent(in) :: IA
        integer,dimension(nnz),intent(in) :: JA
        complex(kind=(kind(1.0d0))),dimension(Nnn,Nnn),intent(inout) :: H_unitcell

        integer :: i,j,k
        complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: IdentityMatrix
        complex(kind=(kind(1.0d0))),dimension(:),allocatable :: psaz
        complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: G_full

        !!! for pardiso !!!
        integer :: MAXFCT,MNUM,MTYPE,MSGLVL,PHASE,idum
        integer(8),dimension(:),allocatable :: pt
        integer,dimension(:),allocatable :: iparm
        integer :: pardiso_info

        !!! for ZSYTRF/ZSYTRI
        integer,dimension(:),allocatable :: ipiv
        complex(kind=(kind(1.0d0))),dimension(:),allocatable :: work
        integer :: lwork,sytrf_info


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!   solve using Pardiso   !!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        MAXFCT=1
        MNUM=1
        MTYPE=3     ! 1 for real and spd 3 for complex and sdp
        MSGLVL=0     !0- no output, 1- output
        allocate(pt(64))
        allocate(iparm(64))
        pt=0
        call pardisoinit(PT,MTYPE,IPARM)
        !IPARM(11,:)=0 ! disable scaling
        PHASE=13 ! 13


        allocate(IdentityMatrix(Nn,Nnn))
        IdentityMatrix=(0.0d0,0.0d0)
        do i=1,Nnn
            IdentityMatrix(i,i)=(1.0d0,0.0d0)
        enddo

        allocate(psaz(nnz))

        allocate(G_full(Nn,Nnn))

        psaz(1:nnz)=Ze*S(1:nnz)-H(1:nnz)
        call PARDISO(pt,MAXFCT,MNUM,MTYPE,PHASE,Nn,psaz(1),IA,JA,idum,Nnn,IPARM,MSGLVL,IdentityMatrix,G_full,pardiso_info)


        H_unitcell(1:Nnn,1:Nnn)=G_full(1:Nnn,1:Nnn) !!! store Green's function_unitcell in H_unitcell

        print *,'toto0'

        ! allocate(ipiv(Nnn))
        ! lwork=Nnn
        ! allocate(work(lwork))
        ! call ZSYTRF('U',Nnn,H_unitcell,Nnn,ipiv,work,lwork,sytrf_info)
        ! call ZSYTRI('U',Nnn,H_unitcell,Nnn,ipiv,work,sytrf_info)

        ! deallocate(pt,iparm)
        ! deallocate(IdentityMatrix,psaz,G_full)
        ! deallocate(ipiv,work)


    end subroutine GreenFunction_Projection




    subroutine GreenFunction_SparseHamiltonian(Ze,N,nnz,H,S,IA,JA,GreenFunction)

        complex(kind=(kind(1.0d0))),intent(in) :: Ze
        integer,intent(in) :: N,nnz
        double precision,dimension(nnz),intent(in) :: H,S
        integer,dimension(N+1),intent(in) :: IA
        integer,dimension(nnz),intent(in) :: JA
        complex(kind=(kind(1.0d0))),dimension(N,N),intent(inout) :: GreenFunction

        integer :: i,j,k
        complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: IdentityMatrix
        complex(kind=(kind(1.0d0))),dimension(:),allocatable :: psaz
        complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: G_temp

        !!! for pardiso !!!
        integer :: MAXFCT,MNUM,MTYPE,MSGLVL,PHASE,idum
        integer(8),dimension(:),allocatable :: pt
        integer,dimension(:),allocatable :: iparm
        integer :: pardiso_info

        !!! for ZSYTRF/ZSYTRI
        integer,dimension(:),allocatable :: ipiv
        complex(kind=(kind(1.0d0))),dimension(:),allocatable :: work
        integer :: lwork,sytrf_info


        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        !!!!   solve using Pardiso   !!!!
        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
        MAXFCT=1
        MNUM=1
        MTYPE=3     ! 1 for real and spd 3 for complex and sdp
        MSGLVL=0     !0- no output, 1- output
        allocate(pt(64))
        allocate(iparm(64))
        pt=0
        call pardisoinit(PT,MTYPE,IPARM)
        !IPARM(11,:)=0 ! disable scaling
        PHASE=13 ! 13


        allocate(IdentityMatrix(N,N))
        IdentityMatrix=(0.0d0,0.0d0)
        do i=1,N
            IdentityMatrix(i,i)=(1.0d0,0.0d0)
        enddo

        allocate(psaz(nnz))

        allocate(G_temp(N,N))

        psaz(1:nnz)=Ze*S(1:nnz)-H(1:nnz)
        call PARDISO(pt,MAXFCT,MNUM,MTYPE,PHASE,N,psaz(1),IA,JA,idum,N,IPARM,MSGLVL,IdentityMatrix,G_temp,pardiso_info)


        GreenFunction=G_temp !!! store Green's function_unitcell in H_unitcell


    end subroutine GreenFunction_SparseHamiltonian









    subroutine build_block_identity_csr(N, Np, row_ptr, col_ind, vals, info)
        !--------------------------------------------------------------------
        ! Build CSR for A (N x Np), N > Np:
        !   A(1:Np, 1:Np) = I_{Np}
        !   A(Np+1:N, 1:N-Np) = I_{N-Np}
        ! All other entries are zero.
        !
        ! Output CSR (1-based):
        !   row_ptr(1..N+1): start index in col_ind/vals for each row;
        !                    row_ptr(N+1) = nnz + 1
        !   col_ind(1..nnz): column indices of nonzeros (1..Np)
        !   vals(1..nnz)   : nonzero values (all 1.0)
        !--------------------------------------------------------------------
        implicit none
        integer, intent(in)                     :: N, Np
        integer, allocatable, intent(out)       :: row_ptr(:), col_ind(:)
        complex(kind=kind(1.0d0)), allocatable, intent(out)      :: vals(:)
        integer, intent(out), optional          :: info
    
        integer :: nnz, i, k
    
        ! Basic checks
        if (N <= Np .or. Np <= 0) then
        if (present(info)) info = -1
        allocate(row_ptr(1)); row_ptr = 1
        allocate(col_ind(0))
        allocate(vals(0))
        return
        end if
    
        nnz = N  ! Np (top I) + (N-Np) (bottom I)
        allocate(row_ptr(N+1))
        allocate(col_ind(nnz))
        allocate(vals(nnz))
    
        k = 1
    
        ! Top-left I_{Np}: rows 1..Np, col = row
        do i = 1, Np
        row_ptr(i) = k
        col_ind(k) = i
        vals(k)    = (1.0d0,0.0d0)
        k = k + 1
        end do
    
        ! Bottom identity: rows Np+1..N, col = i - Np  (1..N-Np)
        do i = Np + 1, N
        row_ptr(i) = k
        col_ind(k) = i - Np
        vals(k)    = (1.0d0,0.0d0)
        k = k + 1
        end do
    
        row_ptr(N+1) = nnz + 1
    
        if (present(info)) info = 0
    end subroutine build_block_identity_csr



    subroutine build_csr_pbc(N, N1, N2, a, ia, ja, a0, ia0, ja0, info)
    !------------------------------------------------------------------
    ! Build (N1+N2) x (N1+N2) superblock CSR a0, ia0, ja0
    ! from an N x N CSR matrix A = (a, ia, ja), with N = 2*N1 + N2.
    !
    ! Block operations implemented:
    !  7 -> 1, 8 -> 2, 9 -> 3, then 3 -> 1, and 6 -> 4.
    !
    ! Effectively:
    !  B11 = A11 + A31 + A13 + A33
    !  B12 = A12 + A32
    !  B21 = A21 + A23
    !  B22 = A22
    !
    ! CSR is 1-based: ia(1)=1, ia(N+1)=nnz+1. Columns sorted in output.
    !------------------------------------------------------------------
        implicit none
        integer, intent(in)            :: N, N1, N2
        double precision, intent(in)           :: a(:)
        integer, intent(in)            :: ia(:), ja(:)
        double precision, allocatable, intent(out) :: a0(:)
        integer, allocatable, intent(out)  :: ia0(:), ja0(:)
        integer, intent(out), optional :: info

        integer :: M, nnzA, i, r, r_partner, k
        integer :: startk, endk, c, cd, nnz_row, total_nnz
        integer, allocatable :: mark(:), pos(:), touched(:)
        integer, allocatable :: row_nnz(:)
        integer :: tcnt
        integer :: p, j, jj
        integer :: L
        integer :: cj, idx
        double precision, allocatable :: vals_tmp(:)
        integer, allocatable :: cols_tmp(:)
        
        double precision :: vtmp

        !-------------------- checks --------------------
        if (present(info)) info = 0
        if (N1 <= 0 .or. N2 <= 0) then
        if (present(info)) info = -1
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        if (N /= 2*N1 + N2) then
        if (present(info)) info = -2
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        if (size(ia) < N+1) then
        if (present(info)) info = -3
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        nnzA = ia(N+1) - 1
        if (nnzA < 0 .or. size(ja) < nnzA .or. size(a) < nnzA) then
        if (present(info)) info = -4
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        M = N1 + N2  ! target dimension

        ! Workspace
        allocate(mark(M));      mark = 0          ! 0 = unseen; >0 used to flag seen
        allocate(pos(M));       pos  = 0          ! position of column in row buffer
        allocate(touched(M));                    ! list of columns touched per row
        allocate(row_nnz(M));   row_nnz = 0
        allocate(cols_tmp(M));                  ! per-row temporary columns
        allocate(vals_tmp(M));                  ! per-row temporary values

        !-------------------- PASS 1: count nnz per output row --------------------
        do i = 1, M
        tcnt = 0

        if (i <= N1) then
            ! Top-block result row: sum rows i and i+M with fold of 3rd-block columns
            r = i
            do k = ia(r), ia(r+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M   ! fold 3rd column-block left
                if (mark(cd) == 0) then
                    tcnt = tcnt + 1
                    touched(tcnt) = cd
                    mark(cd) = 1
                end if
            end do

            r_partner = i + M
            do k = ia(r_partner), ia(r_partner+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M
                if (mark(cd) == 0) then
                    tcnt = tcnt + 1
                    touched(tcnt) = cd
                    mark(cd) = 1
                end if
            end do
        else
            ! Middle-block result row: use row i, fold 3rd-block columns left
            r = i
            do k = ia(r), ia(r+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M
                if (mark(cd) == 0) then
                    tcnt = tcnt + 1
                    touched(tcnt) = cd
                    mark(cd) = 1
                end if
            end do
        end if

        row_nnz(i) = tcnt
        ! clear marks
        do j = 1, tcnt
            mark( touched(j) ) = 0
        end do
        end do

        ! Build ia0 and total nnz
        allocate(ia0(M+1))
        ia0(1) = 1
        total_nnz = 0
        do i = 1, M
        total_nnz = total_nnz + row_nnz(i)
        ia0(i+1) = ia0(i) + row_nnz(i)
        end do

        allocate(a0(total_nnz))
        allocate(ja0(total_nnz))

        !-------------------- PASS 2: fill values, sum duplicates, sort per row ----
        do i = 1, M
        L = 0
        ! reset per-row structures
        ! (pos marks position; touched stores the list of columns used)
        ! top part
        if (i <= N1) then
            r = i
            do k = ia(r), ia(r+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M
                idx = pos(cd)
                if (idx == 0) then
                    L = L + 1
                    pos(cd) = L
                    cols_tmp(L) = cd
                    vals_tmp(L) = a(k)
                    touched(L)  = cd
                else
                    vals_tmp(idx) = vals_tmp(idx) + a(k)
                end if
            end do

            r_partner = i + M
            do k = ia(r_partner), ia(r_partner+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M
                idx = pos(cd)
                if (idx == 0) then
                    L = L + 1
                    pos(cd) = L
                    cols_tmp(L) = cd
                    vals_tmp(L) = a(k)
                    touched(L)  = cd
                else
                    vals_tmp(idx) = vals_tmp(idx) + a(k)
                end if
            end do
        else
            r = i
            do k = ia(r), ia(r+1)-1
                c = ja(k)
                if (c <= 0 .or. c > N) cycle
                cd = c
                if (cd > M) cd = cd - M
                idx = pos(cd)
                if (idx == 0) then
                    L = L + 1
                    pos(cd) = L
                    cols_tmp(L) = cd
                    vals_tmp(L) = a(k)
                    touched(L)  = cd
                else
                    vals_tmp(idx) = vals_tmp(idx) + a(k)
                end if
            end do
        end if

        ! Simple insertion sort by column index (stable, fine per row)
        do j = 2, L
            cj = cols_tmp(j)
            startk = j
            endk   = j
            ! reuse startk as temp index var
            ! store values
            
            vtmp = vals_tmp(j)
            jj = j - 1
            do while (jj >= 1 .and. cols_tmp(jj) > cj)
                cols_tmp(jj+1) = cols_tmp(jj)
                vals_tmp(jj+1) = vals_tmp(jj)
                jj = jj - 1
            end do
            cols_tmp(jj+1) = cj
            vals_tmp(jj+1) = vtmp
        end do

        ! Copy into CSR output
        p = ia0(i)
        do j = 1, L
            ja0(p+j-1) = cols_tmp(j)
            a0(p+j-1)  = vals_tmp(j)
        end do

        ! clear pos for next row
        do j = 1, L
            pos( touched(j) ) = 0
        end do
        end do

    end subroutine build_csr_pbc








    subroutine build_superblock_4to3(N, N1, N2, N3, a, ia, ja, a0, ia0, ja0, info)
    !-----------------------------------------------------------------------
    ! Build (N1+N2+N3) x (N1+N2+N3) CSR from an N x N CSR A with
    ! row/col blocks (N1 | N2 | N1 | N3), N must equal 2*N1 + N2 + N3.
    !
    ! Operations:
    !   1) Fold row-block 3 into row-block 1: (9->1, 10->2, 11->3, 12->4)
    !   2) Fold col-block 3 into col-block 1: (3->1, 7->5, 11->9, 15->13)
    !   3) Remove the 3rd block row & column; keep blocks (1,2,4) -> (1,2,3).
    !
    ! Effect as index mapping (1-based CSR):
    !  - Output has M = N1 + N2 + N3 rows/cols.
    !  - For output rows:
    !       i = 1..N1:           source rows r = i and r2 = i + (N1+N2)  (add)
    !       i = N1+1..N1+N2:     source row  r = i
    !       i = N1+N2+1..M:      source row  r = i + N1        (skip removed block)
    !  - For columns of any source row entry with original column c:
    !       if      c <= N1                         => cf = c
    !       else if c <= N1 + N2                    => cf = c
    !       else if c <= N1 + N2 + N1               => cf = c - (N1 + N2)   (fold col block 3 -> 1)
    !       else                                    => cf = c - N1          (shift col block 4 left by N1)
    !
    ! Input CSR must be 1-based: ia(1)=1, ia(N+1)=nnz+1, ja in [1..N].
    ! Output CSR is 1-based and sorted by column per row. Duplicates summed.
    !-----------------------------------------------------------------------
        implicit none
        integer, intent(in)                            :: N, N1, N2, N3
        double precision, intent(in)                   :: a(:)
        integer, intent(in)                            :: ia(:), ja(:)
        double precision, allocatable, intent(out)     :: a0(:)
        integer,  allocatable, intent(out)             :: ia0(:), ja0(:)
        integer,  intent(out), optional                :: info

        integer :: M, nnzA, i, k, r, r2
        integer :: c, cf, total_nnz
        integer :: i_start, i_end
        integer :: L, p, j, jj
        integer :: tcnt
        integer :: cj
        double precision :: vtmp

        integer,  allocatable :: mark(:), pos(:), touched(:), row_nnz(:), cols_tmp(:)
        double precision, allocatable :: vals_tmp(:)

        !-------------------- basic checks --------------------
        if (present(info)) info = 0
        if (N1 <= 0 .or. N2 <= 0 .or. N3 <= 0) then
        if (present(info)) info = -1
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        if (N /= 2*N1 + N2 + N3) then
        if (present(info)) info = -2
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        if (size(ia) < N+1) then
        if (present(info)) info = -3
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        nnzA = ia(N+1) - 1
        if (nnzA < 0 .or. size(ja) < nnzA .or. size(a) < nnzA) then
        if (present(info)) info = -4
        allocate(ia0(1)); ia0 = 1
        allocate(ja0(0)); allocate(a0(0))
        return
        end if

        M = N1 + N2 + N3

        !-------------------- workspaces --------------------
        allocate(mark(M));    mark = 0
        allocate(pos(M));     pos  = 0
        allocate(touched(M))
        allocate(row_nnz(M)); row_nnz = 0
        allocate(cols_tmp(M))
        allocate(vals_tmp(M))

        !==================== PASS 1: count nnz per output row ====================
        do i = 1, M
        tcnt = 0

        if (i <= N1) then
            ! rows from block 1 + block 3
            r  = i
            r2 = i + (N1 + N2)

            ! row r
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (mark(cf) == 0) then
                tcnt = tcnt + 1
                touched(tcnt) = cf
                mark(cf) = 1
            end if
            end do

            ! row r2 (add)
            do k = ia(r2), ia(r2+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (mark(cf) == 0) then
                tcnt = tcnt + 1
                touched(tcnt) = cf
                mark(cf) = 1
            end if
            end do

        else if (i <= N1 + N2) then
            ! rows from block 2 only
            r = i
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (mark(cf) == 0) then
                tcnt = tcnt + 1
                touched(tcnt) = cf
                mark(cf) = 1
            end if
            end do

        else
            ! rows from block 4 (shift up by N1)
            r = i + N1
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (mark(cf) == 0) then
                tcnt = tcnt + 1
                touched(tcnt) = cf
                mark(cf) = 1
            end if
            end do
        end if

        row_nnz(i) = tcnt
        do j = 1, tcnt
            mark( touched(j) ) = 0
        end do
        end do

        allocate(ia0(M+1))
        ia0(1) = 1
        total_nnz = 0
        do i = 1, M
        total_nnz = total_nnz + row_nnz(i)
        ia0(i+1) = ia0(i) + row_nnz(i)
        end do

        if (total_nnz <= 0) then
        allocate(a0(0)); allocate(ja0(0))
        return
        end if

        allocate(a0(total_nnz))
        allocate(ja0(total_nnz))

        !==================== PASS 2: fill & sort per row =========================
        do i = 1, M
        L = 0

        if (i <= N1) then
            ! row i
            r  = i
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (pos(cf) == 0) then
                L = L + 1
                pos(cf)      = L
                cols_tmp(L)  = cf
                vals_tmp(L)  = a(k)
                touched(L)   = cf
            else
                vals_tmp(pos(cf)) = vals_tmp(pos(cf)) + a(k)
            end if
            end do

            ! row i + (N1+N2)
            r2 = i + (N1 + N2)
            do k = ia(r2), ia(r2+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (pos(cf) == 0) then
                L = L + 1
                pos(cf)      = L
                cols_tmp(L)  = cf
                vals_tmp(L)  = a(k)
                touched(L)   = cf
            else
                vals_tmp(pos(cf)) = vals_tmp(pos(cf)) + a(k)
            end if
            end do

        else if (i <= N1 + N2) then
            r = i
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (pos(cf) == 0) then
                L = L + 1
                pos(cf)      = L
                cols_tmp(L)  = cf
                vals_tmp(L)  = a(k)
                touched(L)   = cf
            else
                vals_tmp(pos(cf)) = vals_tmp(pos(cf)) + a(k)
            end if
            end do

        else
            r = i + N1
            do k = ia(r), ia(r+1)-1
            c = ja(k)
            if (c < 1 .or. c > N) cycle
            if      (c <= N1)               then; cf = c
            else if (c <= N1 + N2)          then; cf = c
            else if (c <= N1 + N2 + N1)     then; cf = c - (N1 + N2)
            else                                   ; cf = c - N1
            end if
            if (pos(cf) == 0) then
                L = L + 1
                pos(cf)      = L
                cols_tmp(L)  = cf
                vals_tmp(L)  = a(k)
                touched(L)   = cf
            else
                vals_tmp(pos(cf)) = vals_tmp(pos(cf)) + a(k)
            end if
            end do
        end if

        ! insertion sort by column
        do j = 2, L
            cj   = cols_tmp(j)
            vtmp = vals_tmp(j)
            jj = j - 1
            do while (jj >= 1 .and. cols_tmp(jj) > cj)
            cols_tmp(jj+1) = cols_tmp(jj)
            vals_tmp(jj+1) = vals_tmp(jj)
            jj = jj - 1
            end do
            cols_tmp(jj+1) = cj
            vals_tmp(jj+1) = vtmp
        end do

        p = ia0(i)
        do j = 1, L
            ja0(p + j - 1) = cols_tmp(j)
            a0 (p + j - 1) = vals_tmp(j)
        end do

        ! clear pos for used columns
        do j = 1, L
            pos( touched(j) ) = 0
        end do
        end do

    end subroutine build_superblock_4to3



end module nlfeast_sigma