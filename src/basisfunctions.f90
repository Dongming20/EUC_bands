module basisfunctions

    use class_linkedlist
    use tools

    implicit none
    ! #ifdef MPI
      ! include 'mpif.h'
    ! #endif



    public

    type zcsr
     integer ::n,m,nnz
     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: sa
     integer,dimension(:),allocatable :: isa,jsa
     !complex(kind=(kind(1.0d0))),dimension(:,:),allocatable :: f,g,x,s
  end type zcsr

    type :: matrix
        integer,dimension(:),allocatable :: col
        complex(kind=(kind(1.0d0))),dimension(:),allocatable :: A,S
    end type

    type :: psi_gauss
        double precision,dimension(:),allocatable :: state_value,location
    end type


    integer,allocatable :: Nnn_x1,Nnn_x2,Nee_x1,Nee_x2,Nbc_x1,Nbc_x2

    !!!! Basis !!!!
    double precision, dimension(:,:), allocatable :: point,point_g,point_pbc_g,point_x1,point_x2,gpoint_x1,gpoint_x2
    double precision, dimension(:,:), allocatable :: point_pbc_g_x1,point_pbc_g_x2
    double precision, dimension(:,:,:), allocatable :: pxyz_g_Rn,pxyz_Rn
    double precision, dimension(:,:,:), allocatable :: gpoint_Rn
    integer, dimension(:,:), allocatable :: ele_Rn_idx
    double precision, dimension(:,:,:), allocatable :: point_pbc_g_Rn,point_pbc_g_Rn2,point_pbc_g_Rn_complexconjugate
    integer, dimension(:), allocatable :: color_prime,color_new,color_new1
    integer, dimension(:), allocatable :: color,color_element,color2,color_x1,color_x2
    integer, dimension(:,:), allocatable :: ele,ele_prime,ele_prime2
    integer,dimension(:,:),allocatable :: ele_pbc,ele_pbc_prime,ele_x1,ele_x2
    double precision, dimension(:), allocatable :: phi_p2,phi_p3
    double precision, dimension(:,:), allocatable :: phi_p2_del,phi_p3_del
    ! double precision, dimension(1:3,1:3) :: J0,Jit,  J1,Jit1,  J2,Jit2, J20,Jit20
    double precision, allocatable :: Jdet,Jdet1,Jdet2,Jdet20
    double precision, dimension(:,:), allocatable :: p1_matrix,p2_matrix,p3_matrix

    integer,dimension(:),allocatable :: ele_x1_idx,ele_x2_idx

    double precision :: Jdet_x
    double precision,dimension(:,:),allocatable :: J0_x,Jit_x

    double precision, dimension(:), allocatable :: efem_phi
    double precision, dimension(:,:), allocatable :: efem_phi_grad,efem_1s_grad,h_grad
    integer,dimension(:),allocatable :: enriched_node,enriched
    integer,dimension(:,:),allocatable :: enriched_ele

    ! double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz
    ! double precision, dimension(1:4,1:4) :: p1_matrix
    ! double precision, dimension(1:10,1:10) :: p2_matrix
    ! double precision, dimension(1:20,1:20) :: p3_matrix
    ! double precision, dimension(1:11,1:3) :: gpoint
    ! double precision, dimension(1:11) :: gweight

    double precision, allocatable :: psi_square_100,psi_square_200,psi_square_21x,psi_square_21y,psi_square_21z
    double precision, allocatable :: psi_square_300,psi_square_31x,psi_square_31y,psi_square_31z,d

    double precision, dimension(:,:), allocatable :: J0,Jit,J1,Jit1,J2,Jit2,J20,Jit20,localpoint
    
    type :: gauss_3D
        double precision,dimension(:,:),allocatable :: point
        double precision,dimension(:),allocatable :: weight
    end type

    type(gauss_3D),allocatable :: quadrature_3d

    double precision, dimension(:,:), allocatable :: gpoint,gpoint5,gpoint10,gpoint14,gpoint15,gpoint24,gpoint31,gpoint45
    double precision, dimension(:), allocatable :: gweight,gweight5,gweight10,gweight14,gweight15,gweight24,gweight31,gweight45
    

    ! double precision, dimension(1:10,1:3) :: localpointp2
    ! double precision, dimension(1:20,1:3) :: localpointp3

    double precision,dimension(:,:),allocatable :: ElementCentroid

    double precision,dimension(:),allocatable :: volume,volume_pbc,volume_x1,volume_x2
    type(psi_gauss),dimension(:,:),allocatable :: psi_g,psi_g0,nvi_g,psi_g1
    double precision, dimension(:,:), allocatable :: psi,psi_1,psi_2,psi_i,psi_GW,psi_GW_g,psi_GW0,psi_gauss0,psi_gauss_prime
    double precision, dimension(:,:), allocatable :: psi_transformed,psi_transformed2,psi_transformed2_g,psi_tt,psi_tt_g
    complex(kind=(kind(1.0d0))), dimension(:,:), allocatable :: psi_complex
    double precision, dimension(:,:), allocatable :: psi_cluster,psi_point_g_cluster
    double precision, dimension(:,:), allocatable :: psi_cluster1,psi_point_g_cluster1,psi_cluster2,psi_point_g_cluster2
    double precision, dimension(:,:), allocatable :: psi_cluster3,psi_point_g_cluster3,psi_cluster4,psi_point_g_cluster4
    double precision, dimension(:,:), allocatable :: psi_cluster5,psi_point_g_cluster5,psi_cluster6,psi_point_g_cluster6
    double precision, dimension(:,:), allocatable :: psi_cluster7,psi_point_g_cluster7,psi_cluster8,psi_point_g_cluster8
    double precision, dimension(:,:,:), allocatable :: psi_cluster_tensor,psi_point_g_cluster_tensor
    double precision, dimension(:,:), allocatable :: psi_cluster_tensor_x1,psi_cluster_tensor_x2
    double precision, dimension(:,:), allocatable :: psi_point_g_cluster_tensor_x1,psi_point_g_cluster_tensor_x2

    double precision, dimension(:,:,:), allocatable :: psi_g_GW_Rn

    double precision, dimension(:,:), allocatable :: Tmatrix

    ! double precision,dimension(:),allocatable :: E_GW

    double precision,dimension(:,:),allocatable :: psi_point_g

    ! complex(kind=(kind(1.0d0))),dimension(:,:), allocatable :: psi_GW,psi_GW_g

    double precision, dimension(:), allocatable :: A,B,B0,A00,usa,usb,H_dft,usa_dft,quaternion_A,H,H0
    complex(kind=(kind(1.0d0))) ,dimension(:),allocatable :: psaz_dft
    double precision, dimension(:,:), allocatable :: Btemp
    integer, dimension(:), allocatable :: IA, JA, IB, JB,IA0, JA0,IA_pntrb,IA_pntre,uisa,ujsa,quaternion_IA,quaternion_JA
    complex(kind=(kind(1.0d0))), dimension(:), allocatable :: B_complex,H_complex
    complex(kind=(kind(1.0d0))), dimension(:,:), allocatable :: C

    double precision, dimension(:), allocatable :: C_x1,C_x2,A_x1,A_x2,B_x1,B_x2,A0_x1,A0_x2
    complex(kind=(kind(1.0d0))) ,dimension(:),allocatable :: zC_x1,zC_x2
    integer, dimension(:), allocatable :: ic_x1,ic_x2,jc_x1,jc_x2,ia_x1,ia_x2,ja_x1,ja_x2
    integer :: nnz_AB_x1,nnz_AB_x2

    double precision, dimension(:), allocatable :: Mapping_x1,Mapping_x2
    integer, dimension(:), allocatable :: im_x1,im_x2,jm_x1,jm_x2

    double precision, dimension(:), allocatable :: H_prime,S_prime,H_prime0,S_prime0,A_prime0,A_prime00,H_prime_h
    complex(kind=(kind(1.0d0))), dimension(:), allocatable :: H_prime_complex,S_prime_complex,H_prime_h_complex
    integer, dimension(:), allocatable :: IA_pbc,JA_pbc,IA_pbc0,JA_pbc0,IA0_pntrb,IA0_pntre

    integer,allocatable :: neigh_size,neigh_pbc_size,neigh_pbc_prime_size

    double precision, dimension(:,:), allocatable :: H_dense,S_dense,B_dense
    double precision, dimension(:,:), allocatable :: H_dense_psi

    double precision, dimension(:,:), allocatable :: Hhf_dense

    double precision, dimension(:,:), allocatable :: H0_dense,H1_dense,V_dense,Vt_dense,S0_dense,S1_dense,SV_dense,SVt_dense
    double precision, dimension(:,:), allocatable :: G1_pbc,Sigma,NNtemp1,NNtemp2
    complex(kind=(kind(1.0d0))), dimension(:,:), allocatable :: zG1,zSigma,zNNtemp1,zNNtemp2,zNNtemp
    complex(kind=(kind(1.0d0))), dimension(:,:,:), allocatable :: zSigma_temp

    double precision, dimension(:), allocatable :: H0_pbc,H1_pbc,V_pbc,S0_pbc,S1_pbc,SV_pbc
    complex(kind=(kind(1.0d0))), dimension(:), allocatable :: T0_pbc,T1_pbc,TV_pbc
    integer, dimension(:), allocatable :: IA0_pbc,JA0_pbc,IA1_pbc,JA1_pbc,IAV_pbc,JAV_pbc
    integer, dimension(:), allocatable :: IA0_pbc_pntrb,IA0_pbc_pntre,IA1_pbc_pntrb,IA1_pbc_pntre,IAV_pbc_pntrb,IAV_pbc_pntre

    ! integer :: nnza0,nnza1,nnzav
    ! double precision, dimension(:), allocatable :: usa0,usb0,usa1,usb1
    ! complex(kind=kind(1.0d0)) ,dimension(:),allocatable :: sAztemp
    ! complex(kind=kind(1.0d0)) ,dimension(:,:),allocatable :: saz,psaz,saz1
    ! integer, dimension(:), allocatable :: uisa0,ujsa0,uisa1,ujsa1


    !!!!!!!!!!!!!!!! Hartree Fock variables !!!!!!!!!!!!!!
    double precision, dimension(:,:), allocatable :: psii,psig
    double precision, dimension(:,:,:), allocatable :: psi_previous,error_previous
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    type(LinkedList) ,dimension(:),allocatable:: neigh_AB,neigh_V,neigh_AB0,neigh_C,quaternion,neigh_pbc,neigh_pbc_prime
    type(LinkedList) ,dimension(:),allocatable:: neigh_C_x1,neigh_C_x2,neigh_AB_x1,neigh_AB_x2
    type(matrix), dimension(:), allocatable :: row,row0
    integer,dimension(:),allocatable :: BC,BC2,BC_x1,BC_x2
    integer,dimension(:),allocatable :: BC2_map,BC_x1_map,BC_x2_map

    double precision,dimension(:,:),allocatable :: point_mesh,point_mesh1
    integer, dimension(:,:), allocatable :: ele_mesh

    double precision,dimension(:),allocatable :: nq,ni,nq_g,ni_xc,ni_g
    double precision,dimension(:,:),allocatable :: ni_previous

    double precision,dimension(:,:),allocatable :: nq_gradient,nq_g_gradient
    double precision,dimension(:,:,:),allocatable :: psi_gradient

    integer,dimension(:,:),allocatable :: node_arranged,node_arranged_rest

    double precision,dimension(:,:),allocatable :: cxyz,cxyz_s
    ! integer :: Nxyz,Nxyz_s

    double precision,dimension(:,:),allocatable :: matBC

    CHARACTER(len=:), dimension(:), allocatable :: matdescrb
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescra
    CHARACTER(len=:) ,dimension(:), allocatable :: matdescrc


    double precision,dimension(:),allocatable :: volumegweight,volumegweight_pbc,volumegweight_x1,volumegweight_x2
    type(LinkedList) ,dimension(:),allocatable:: neigh_NnToNg
    double precision, dimension(:), allocatable :: NnToNg,NnToNg_temp
    integer, dimension(:), allocatable :: NnToNg_IA,NnToNg_JA,NnToNg_IA_pntrb,NnToNg_IA_pntre

    type(LinkedList) ,dimension(:),allocatable:: neigh_NnToNg_pbc
    double precision, dimension(:), allocatable :: NnToNg_pbc
    complex(kind=(kind(1.0d0))), dimension(:), allocatable :: NnToNg_pbc_complex
    integer, dimension(:), allocatable :: NnToNg_IA_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc_pntrb,NnToNg_IA_pbc_pntre
    


    contains



    subroutine jacobian(e1,e2,e3,e4)

        !! for LAPACK  
        integer,intent(in) :: e1,e2,e3,e4!,lwork
        integer :: info,n
        double precision,dimension(:),allocatable :: work, ipiv
    
        J0(1,1) = point(e2,1)-point(e1,1)
        J0(1,2) = point(e3,1)-point(e1,1)
        J0(1,3) = point(e4,1)-point(e1,1)
        J0(2,1) = point(e2,2)-point(e1,2)
        J0(2,2) = point(e3,2)-point(e1,2)
        J0(2,3) = point(e4,2)-point(e1,2)
        J0(3,1) = point(e2,3)-point(e1,3)
        J0(3,2) = point(e3,3)-point(e1,3)
        J0(3,3) = point(e4,3)-point(e1,3)
    
        Jdet=J0(1,1)*(J0(2,2)*J0(3,3)-J0(2,3)*J0(3,2))&
                 -J0(1,2)*(J0(2,1)*J0(3,3)-J0(2,3)*J0(3,1))&
                 +J0(1,3)*(J0(2,1)*J0(3,2)-J0(2,2)*J0(3,1))
    
        allocate(work(3))
        allocate(ipiv(3))
        Jit = J0
        n = 3
    
        call DGETRF(n, n, Jit, n, ipiv, info)
        call DGETRI(n, Jit, n, ipiv, work, n, info)
        
        Jit = transpose(Jit)

        deallocate(work)
        deallocate(ipiv)
    
    end subroutine jacobian



    subroutine jacobian_x(p1,p2,p3,p4,J0_x,Jdet_x,Jit_x)

      !! for LAPACK  
      ! integer,intent(in) :: e1,e2,e3,e4!,lwork
      double precision,dimension(3),intent(in) :: p1,p2,p3,p4
      double precision,dimension(3,3),intent(out) :: J0_x
      double precision,intent(out) :: Jdet_x
      double precision,dimension(3,3),intent(out) :: Jit_x
      integer :: info,n
      double precision,dimension(3,3) :: J0_x_temp,Jit_x_temp
      double precision,dimension(3) :: work, ipiv
  
      ! J0(1,1) = point(e2,1)-point(e1,1)
      ! J0(1,2) = point(e3,1)-point(e1,1)
      ! J0(1,3) = point(e4,1)-point(e1,1)
      ! J0(2,1) = point(e2,2)-point(e1,2)
      ! J0(2,2) = point(e3,2)-point(e1,2)
      ! J0(2,3) = point(e4,2)-point(e1,2)
      ! J0(3,1) = point(e2,3)-point(e1,3)
      ! J0(3,2) = point(e3,3)-point(e1,3)
      ! J0(3,3) = point(e4,3)-point(e1,3)

      J0_x(1,1) = p2(1)-p1(1)
      J0_x(1,2) = p3(1)-p1(1)
      J0_x(1,3) = p4(1)-p1(1)
      J0_x(2,1) = p2(2)-p1(2)
      J0_x(2,2) = p3(2)-p1(2)
      J0_x(2,3) = p4(2)-p1(2)
      J0_x(3,1) = p2(3)-p1(3)
      J0_x(3,2) = p3(3)-p1(3)
      J0_x(3,3) = p4(3)-p1(3)
  
      Jdet_x=J0_x(1,1)*(J0_x(2,2)*J0_x(3,3)-J0_x(2,3)*J0_x(3,2))&
               -J0_x(1,2)*(J0_x(2,1)*J0_x(3,3)-J0_x(2,3)*J0_x(3,1))&
               +J0_x(1,3)*(J0_x(2,1)*J0_x(3,2)-J0_x(2,2)*J0_x(3,1))
  
      ! allocate(work(3))
      ! allocate(ipiv(3))
      Jit_x_temp = J0_x
      n = 3
  
      call DGETRF(n, n, Jit_x_temp, n, ipiv, info)
      call DGETRI(n, Jit_x_temp, n, ipiv, work, n, info)
      
      Jit_x = transpose(Jit_x_temp)

      ! deallocate(work)
      ! deallocate(ipiv)
  
  end subroutine jacobian_x








subroutine jacobian1(x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4)

    !! for LAPACK  
    integer :: info,n!,lwork
    double precision,intent(in) :: x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4
    double precision,dimension(:),allocatable :: work, ipiv
  
    J1(1,1) = x2-x1 ! point(e2,1)-point(e1,1)
    J1(1,2) = x3-x1 ! point(e3,1)-point(e1,1)
    J1(1,3) = x4-x1 ! point(e4,1)-point(e1,1)
    J1(2,1) = y2-y1 ! point(e2,2)-point(e1,2)
    J1(2,2) = y3-y1 ! point(e3,2)-point(e1,2)
    J1(2,3) = y4-y1 ! point(e4,2)-point(e1,2)
    J1(3,1) = z2-z1 ! point(e2,3)-point(e1,3)
    J1(3,2) = z3-z1 ! point(e3,3)-point(e1,3)
    J1(3,3) = z4-z1 ! point(e4,3)-point(e1,3)
  
    Jdet1=J1(1,1)*(J1(2,2)*J1(3,3)-J1(2,3)*J1(3,2))&
             -J1(1,2)*(J1(2,1)*J1(3,3)-J1(2,3)*J1(3,1))&
             +J1(1,3)*(J1(2,1)*J1(3,2)-J1(2,2)*J1(3,1))
  
    allocate(work(3))
    allocate(ipiv(3))
    Jit1 = J1
    n = 3
  
    call DGETRF(n, n, Jit1, n, ipiv, info)
    call DGETRI(n, Jit1, n, ipiv, work, n, info)
    
    Jit1 = transpose(Jit1)

    deallocate(work)
    deallocate(ipiv)
  
  end subroutine jacobian1

  subroutine jacobian2(e1,e2,e3,e4)

    !! for LAPACK  
    integer,intent(in) :: e1,e2,e3,e4!,lwork
    integer :: info,n
    double precision,dimension(:),allocatable :: work, ipiv
  
    J2(1,1) = point_mesh(e2,1)-point_mesh(e1,1)
    J2(1,2) = point_mesh(e3,1)-point_mesh(e1,1)
    J2(1,3) = point_mesh(e4,1)-point_mesh(e1,1)
    J2(2,1) = point_mesh(e2,2)-point_mesh(e1,2)
    J2(2,2) = point_mesh(e3,2)-point_mesh(e1,2)
    J2(2,3) = point_mesh(e4,2)-point_mesh(e1,2)
    J2(3,1) = point_mesh(e2,3)-point_mesh(e1,3)
    J2(3,2) = point_mesh(e3,3)-point_mesh(e1,3)
    J2(3,3) = point_mesh(e4,3)-point_mesh(e1,3)
  
    Jdet2=abs(J2(1,1)*(J2(2,2)*J2(3,3)-J2(2,3)*J2(3,2))&
             -J2(1,2)*(J2(2,1)*J2(3,3)-J2(2,3)*J2(3,1))&
             +J2(1,3)*(J2(2,1)*J2(3,2)-J2(2,2)*J2(3,1)))
  
    allocate(work(3))
    allocate(ipiv(3))
    Jit2 = J2
    n = 3
  
    call DGETRF(n, n, Jit2, n, ipiv, info)
    call DGETRI(n, Jit2, n, ipiv, work, n, info)
    
    Jit2 = transpose(Jit2)

    deallocate(work)
    deallocate(ipiv)
  
  end subroutine jacobian2

  subroutine jacobian20(e1,e2,e3,e4)

    !! for LAPACK  
    integer,intent(in) :: e1,e2,e3,e4!,lwork
    integer :: info,n
    double precision,dimension(:),allocatable :: work, ipiv
  
    J20(1,1) = point_mesh(e2,1)-point_mesh(e1,1)
    J20(1,2) = point_mesh(e3,1)-point_mesh(e1,1)
    J20(1,3) = point_mesh(e4,1)-point_mesh(e1,1)
    J20(2,1) = point_mesh(e2,2)-point_mesh(e1,2)
    J20(2,2) = point_mesh(e3,2)-point_mesh(e1,2)
    J20(2,3) = point_mesh(e4,2)-point_mesh(e1,2)
    J20(3,1) = point_mesh(e2,3)-point_mesh(e1,3)
    J20(3,2) = point_mesh(e3,3)-point_mesh(e1,3)
    J20(3,3) = point_mesh(e4,3)-point_mesh(e1,3)
  
    Jdet20=abs(J20(1,1)*(J20(2,2)*J20(3,3)-J20(2,3)*J20(3,2))&
             -J20(1,2)*(J20(2,1)*J20(3,3)-J20(2,3)*J20(3,1))&
             +J20(1,3)*(J20(2,1)*J20(3,2)-J20(2,2)*J20(3,1)))
  
    allocate(work(3))
    allocate(ipiv(3))
    Jit20 = J20
    n = 3
  
    call DGETRF(n, n, Jit20, n, ipiv, info)
    call DGETRI(n, Jit20, n, ipiv, work, n, info)
    
    Jit20 = transpose(Jit20)

    deallocate(work)
    deallocate(ipiv)
  
  end subroutine jacobian20


  subroutine gauss_quadrature_integral_3D(gauss_quadrature_3D,number_of_points)
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!! the Keast Rule -- https://people.sc.fsu.edu/~jburkardt/datasets/quadrature_rules_tet/quadrature_rules_tet.html
    !!!! number of points : 11,5,10,14,15,24,31,45
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    type(gauss_3D),allocatable,intent(out) :: gauss_quadrature_3D
    integer,intent(in) :: number_of_points

    allocate(gauss_quadrature_3D)
    allocate(gauss_quadrature_3D%point(number_of_points,3))
    allocate(gauss_quadrature_3D%weight(number_of_points))

    select case (number_of_points)

    case (11)

      gauss_quadrature_3D%point(1,:)   = (/0.2500000000000000d0,  0.2500000000000000d0,  0.2500000000000000d0/)
      gauss_quadrature_3D%point(2,:)   = (/0.7857142857142857d0,  0.0714285714285714d0,  0.0714285714285714d0/)
      gauss_quadrature_3D%point(3,:)   = (/0.0714285714285714d0,  0.0714285714285714d0,  0.0714285714285714d0/)
      gauss_quadrature_3D%point(4,:)   = (/0.0714285714285714d0,  0.0714285714285714d0,  0.7857142857142857d0/)
      gauss_quadrature_3D%point(5,:)   = (/0.0714285714285714d0,  0.7857142857142857d0,  0.0714285714285714d0/)
      gauss_quadrature_3D%point(6,:)   = (/0.1005964238332008d0,  0.3994035761667992d0,  0.3994035761667992d0/)
      gauss_quadrature_3D%point(7,:)   = (/0.3994035761667992d0,  0.1005964238332008d0,  0.3994035761667992d0/)
      gauss_quadrature_3D%point(8,:)   = (/0.3994035761667992d0,  0.3994035761667992d0,  0.1005964238332008d0/)
      gauss_quadrature_3D%point(9,:)   = (/0.3994035761667992d0,  0.1005964238332008d0,  0.1005964238332008d0/)
      gauss_quadrature_3D%point(10,:)  = (/0.1005964238332008d0,  0.3994035761667992d0,  0.1005964238332008d0/)
      gauss_quadrature_3D%point(11,:)  = (/0.1005964238332008d0,  0.1005964238332008d0,  0.3994035761667992d0/)

      gauss_quadrature_3D%weight(1)   = -0.0789333333333333d0
      gauss_quadrature_3D%weight(2)   =  0.0457333333333333d0
      gauss_quadrature_3D%weight(3)   =  0.0457333333333333d0
      gauss_quadrature_3D%weight(4)   =  0.0457333333333333d0
      gauss_quadrature_3D%weight(5)   =  0.0457333333333333d0
      gauss_quadrature_3D%weight(6)   =  0.1493333333333333d0
      gauss_quadrature_3D%weight(7)   =  0.1493333333333333d0
      gauss_quadrature_3D%weight(8)   =  0.1493333333333333d0
      gauss_quadrature_3D%weight(9)   =  0.1493333333333333d0
      gauss_quadrature_3D%weight(10)  =  0.1493333333333333d0
      gauss_quadrature_3D%weight(11)  =  0.1493333333333333d0

    case(5)

      gauss_quadrature_3D%point(1,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
      gauss_quadrature_3D%point(2,:) = (/0.5000000000000000d0, 0.1666666666666667d0, 0.1666666666666667d0/)
      gauss_quadrature_3D%point(3,:) = (/0.1666666666666667d0, 0.1666666666666667d0, 0.1666666666666667d0/)
      gauss_quadrature_3D%point(4,:) = (/0.1666666666666667d0, 0.1666666666666667d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(5,:) = (/0.1666666666666667d0, 0.5000000000000000d0, 0.1666666666666667d0/)

      gauss_quadrature_3D%weight(1) = -0.8000000000000000d0
      gauss_quadrature_3D%weight(2) =  0.4500000000000000d0
      gauss_quadrature_3D%weight(3) =  0.4500000000000000d0
      gauss_quadrature_3D%weight(4) =  0.4500000000000000d0
      gauss_quadrature_3D%weight(5) =  0.4500000000000000d0

    case(10)

      gauss_quadrature_3D%point(1 ,:) = (/0.5684305841968444d0, 0.1438564719343852d0, 0.1438564719343852d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.1438564719343852d0, 0.1438564719343852d0, 0.1438564719343852d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.1438564719343852d0, 0.1438564719343852d0, 0.5684305841968444d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.1438564719343852d0, 0.5684305841968444d0, 0.1438564719343852d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(10,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)

      gauss_quadrature_3D%weight(1) = 0.2177650698804054d0
      gauss_quadrature_3D%weight(2) = 0.2177650698804054d0
      gauss_quadrature_3D%weight(3) = 0.2177650698804054d0
      gauss_quadrature_3D%weight(4) = 0.2177650698804054d0
      gauss_quadrature_3D%weight(5) = 0.0214899534130631d0
      gauss_quadrature_3D%weight(6) = 0.0214899534130631d0
      gauss_quadrature_3D%weight(7) = 0.0214899534130631d0
      gauss_quadrature_3D%weight(8) = 0.0214899534130631d0
      gauss_quadrature_3D%weight(9) = 0.0214899534130631d0
      gauss_quadrature_3D%weight(10) = 0.0214899534130631d0

    case(14)

      gauss_quadrature_3D%point(1 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.6984197043243866d0, 0.1005267652252045d0, 0.1005267652252045d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.1005267652252045d0, 0.1005267652252045d0, 0.1005267652252045d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.1005267652252045d0, 0.1005267652252045d0, 0.6984197043243866d0/)
      gauss_quadrature_3D%point(10,:) = (/0.1005267652252045d0, 0.6984197043243866d0, 0.1005267652252045d0/)
      gauss_quadrature_3D%point(11,:) = (/0.0568813795204234d0, 0.3143728734931922d0, 0.3143728734931922d0/)
      gauss_quadrature_3D%point(12,:) = (/0.3143728734931922d0, 0.3143728734931922d0, 0.3143728734931922d0/)
      gauss_quadrature_3D%point(13,:) = (/0.3143728734931922d0, 0.3143728734931922d0, 0.0568813795204234d0/)
      gauss_quadrature_3D%point(14,:) = (/0.3143728734931922d0, 0.0568813795204234d0, 0.3143728734931922d0/)

      gauss_quadrature_3D%weight(1 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(2 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(3 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(4 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(5 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(6 ) = 0.0190476190476190d0
      gauss_quadrature_3D%weight(7 ) = 0.0885898247429807d0
      gauss_quadrature_3D%weight(8 ) = 0.0885898247429807d0
      gauss_quadrature_3D%weight(9 ) = 0.0885898247429807d0
      gauss_quadrature_3D%weight(10) = 0.0885898247429807d0
      gauss_quadrature_3D%weight(11) = 0.1328387466855907d0
      gauss_quadrature_3D%weight(12) = 0.1328387466855907d0
      gauss_quadrature_3D%weight(13) = 0.1328387466855907d0
      gauss_quadrature_3D%weight(14) = 0.1328387466855907d0

    case(15)

      gauss_quadrature_3D%point(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.0000000000000000d0, 0.3333333333333333d0, 0.3333333333333333d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.3333333333333333d0, 0.3333333333333333d0, 0.3333333333333333d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.3333333333333333d0, 0.3333333333333333d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.3333333333333333d0, 0.0000000000000000d0, 0.3333333333333333d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.7272727272727273d0, 0.0909090909090909d0, 0.0909090909090909d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.0909090909090909d0, 0.0909090909090909d0, 0.0909090909090909d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.0909090909090909d0, 0.0909090909090909d0, 0.7272727272727273d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.0909090909090909d0, 0.7272727272727273d0, 0.0909090909090909d0/)
      gauss_quadrature_3D%point(10,:) = (/0.4334498464263357d0, 0.0665501535736643d0, 0.0665501535736643d0/)
      gauss_quadrature_3D%point(11,:) = (/0.0665501535736643d0, 0.4334498464263357d0, 0.0665501535736643d0/)
      gauss_quadrature_3D%point(12,:) = (/0.0665501535736643d0, 0.0665501535736643d0, 0.4334498464263357d0/)
      gauss_quadrature_3D%point(13,:) = (/0.0665501535736643d0, 0.4334498464263357d0, 0.4334498464263357d0/)
      gauss_quadrature_3D%point(14,:) = (/0.4334498464263357d0, 0.0665501535736643d0, 0.4334498464263357d0/)
      gauss_quadrature_3D%point(15,:) = (/0.4334498464263357d0, 0.4334498464263357d0, 0.0665501535736643d0/)

      gauss_quadrature_3D%weight(1 ) = 0.1817020685825351d0
      gauss_quadrature_3D%weight(2 ) = 0.0361607142857143d0
      gauss_quadrature_3D%weight(3 ) = 0.0361607142857143d0
      gauss_quadrature_3D%weight(4 ) = 0.0361607142857143d0
      gauss_quadrature_3D%weight(5 ) = 0.0361607142857143d0
      gauss_quadrature_3D%weight(6 ) = 0.0698714945161738d0
      gauss_quadrature_3D%weight(7 ) = 0.0698714945161738d0
      gauss_quadrature_3D%weight(8 ) = 0.0698714945161738d0
      gauss_quadrature_3D%weight(9 ) = 0.0698714945161738d0
      gauss_quadrature_3D%weight(10) = 0.0656948493683187d0
      gauss_quadrature_3D%weight(11) = 0.0656948493683187d0
      gauss_quadrature_3D%weight(12) = 0.0656948493683187d0
      gauss_quadrature_3D%weight(13) = 0.0656948493683187d0
      gauss_quadrature_3D%weight(14) = 0.0656948493683187d0
      gauss_quadrature_3D%weight(15) = 0.0656948493683187d0

    case(24)

      gauss_quadrature_3D%point(1 ,:) = (/0.3561913862225449d0, 0.2146028712591517d0, 0.2146028712591517d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.2146028712591517d0, 0.2146028712591517d0, 0.2146028712591517d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.2146028712591517d0, 0.2146028712591517d0, 0.3561913862225449d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.2146028712591517d0, 0.3561913862225449d0, 0.2146028712591517d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.8779781243961660d0, 0.0406739585346113d0, 0.0406739585346113d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.0406739585346113d0, 0.0406739585346113d0, 0.0406739585346113d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.0406739585346113d0, 0.0406739585346113d0, 0.8779781243961660d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.0406739585346113d0, 0.8779781243961660d0, 0.0406739585346113d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.0329863295731731d0, 0.3223378901422757d0, 0.3223378901422757d0/)
      gauss_quadrature_3D%point(10,:) = (/0.3223378901422757d0, 0.3223378901422757d0, 0.3223378901422757d0/)
      gauss_quadrature_3D%point(11,:) = (/0.3223378901422757d0, 0.3223378901422757d0, 0.0329863295731731d0/)
      gauss_quadrature_3D%point(12,:) = (/0.3223378901422757d0, 0.0329863295731731d0, 0.3223378901422757d0/)
      gauss_quadrature_3D%point(13,:) = (/0.2696723314583159d0, 0.0636610018750175d0, 0.0636610018750175d0/)
      gauss_quadrature_3D%point(14,:) = (/0.0636610018750175d0, 0.2696723314583159d0, 0.0636610018750175d0/)
      gauss_quadrature_3D%point(15,:) = (/0.0636610018750175d0, 0.0636610018750175d0, 0.2696723314583159d0/)
      gauss_quadrature_3D%point(16,:) = (/0.6030056647916491d0, 0.0636610018750175d0, 0.0636610018750175d0/)
      gauss_quadrature_3D%point(17,:) = (/0.0636610018750175d0, 0.6030056647916491d0, 0.0636610018750175d0/)
      gauss_quadrature_3D%point(18,:) = (/0.0636610018750175d0, 0.0636610018750175d0, 0.6030056647916491d0/)
      gauss_quadrature_3D%point(19,:) = (/0.0636610018750175d0, 0.2696723314583159d0, 0.6030056647916491d0/)
      gauss_quadrature_3D%point(20,:) = (/0.2696723314583159d0, 0.6030056647916491d0, 0.0636610018750175d0/)
      gauss_quadrature_3D%point(21,:) = (/0.6030056647916491d0, 0.0636610018750175d0, 0.2696723314583159d0/)
      gauss_quadrature_3D%point(22,:) = (/0.0636610018750175d0, 0.6030056647916491d0, 0.2696723314583159d0/)
      gauss_quadrature_3D%point(23,:) = (/0.2696723314583159d0, 0.0636610018750175d0, 0.6030056647916491d0/)
      gauss_quadrature_3D%point(24,:) = (/0.6030056647916491d0, 0.2696723314583159d0, 0.0636610018750175d0/)

      gauss_quadrature_3D%weight(1 ) = 0.0399227502581679d0
      gauss_quadrature_3D%weight(2 ) = 0.0399227502581679d0
      gauss_quadrature_3D%weight(3 ) = 0.0399227502581679d0
      gauss_quadrature_3D%weight(4 ) = 0.0399227502581679d0
      gauss_quadrature_3D%weight(5 ) = 0.0100772110553207d0
      gauss_quadrature_3D%weight(6 ) = 0.0100772110553207d0
      gauss_quadrature_3D%weight(7 ) = 0.0100772110553207d0
      gauss_quadrature_3D%weight(8 ) = 0.0100772110553207d0
      gauss_quadrature_3D%weight(9 ) = 0.0553571815436544d0
      gauss_quadrature_3D%weight(10) = 0.0553571815436544d0
      gauss_quadrature_3D%weight(11) = 0.0553571815436544d0
      gauss_quadrature_3D%weight(12) = 0.0553571815436544d0
      gauss_quadrature_3D%weight(13) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(14) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(15) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(16) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(17) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(18) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(19) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(20) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(21) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(22) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(23) = 0.0482142857142857d0
      gauss_quadrature_3D%weight(24) = 0.0482142857142857d0

    case(31)

      gauss_quadrature_3D%point(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.7653604230090441d0, 0.0782131923303186d0, 0.0782131923303186d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.0782131923303186d0, 0.0782131923303186d0, 0.0782131923303186d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.0782131923303186d0, 0.0782131923303186d0, 0.7653604230090441d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.0782131923303186d0, 0.7653604230090441d0, 0.0782131923303186d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.6344703500082868d0, 0.1218432166639044d0, 0.1218432166639044d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.1218432166639044d0, 0.1218432166639044d0, 0.1218432166639044d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.1218432166639044d0, 0.1218432166639044d0, 0.6344703500082868d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.1218432166639044d0, 0.6344703500082868d0, 0.1218432166639044d0/)
      gauss_quadrature_3D%point(10,:) = (/0.0023825066607383d0, 0.3325391644464206d0, 0.3325391644464206d0/)
      gauss_quadrature_3D%point(11,:) = (/0.3325391644464206d0, 0.3325391644464206d0, 0.3325391644464206d0/)
      gauss_quadrature_3D%point(12,:) = (/0.3325391644464206d0, 0.3325391644464206d0, 0.0023825066607383d0/)
      gauss_quadrature_3D%point(13,:) = (/0.3325391644464206d0, 0.0023825066607383d0, 0.3325391644464206d0/)
      gauss_quadrature_3D%point(14,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(15,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(16,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(17,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(18,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
      gauss_quadrature_3D%point(19,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
      gauss_quadrature_3D%point(20,:) = (/0.2000000000000000d0, 0.1000000000000000d0, 0.1000000000000000d0/)
      gauss_quadrature_3D%point(21,:) = (/0.1000000000000000d0, 0.2000000000000000d0, 0.1000000000000000d0/)
      gauss_quadrature_3D%point(22,:) = (/0.1000000000000000d0, 0.1000000000000000d0, 0.2000000000000000d0/)
      gauss_quadrature_3D%point(23,:) = (/0.6000000000000000d0, 0.1000000000000000d0, 0.1000000000000000d0/)
      gauss_quadrature_3D%point(24,:) = (/0.1000000000000000d0, 0.6000000000000000d0, 0.1000000000000000d0/)
      gauss_quadrature_3D%point(25,:) = (/0.1000000000000000d0, 0.1000000000000000d0, 0.6000000000000000d0/)
      gauss_quadrature_3D%point(26,:) = (/0.1000000000000000d0, 0.2000000000000000d0, 0.6000000000000000d0/)
      gauss_quadrature_3D%point(27,:) = (/0.2000000000000000d0, 0.6000000000000000d0, 0.1000000000000000d0/)
      gauss_quadrature_3D%point(28,:) = (/0.6000000000000000d0, 0.1000000000000000d0, 0.2000000000000000d0/)
      gauss_quadrature_3D%point(29,:) = (/0.1000000000000000d0, 0.6000000000000000d0, 0.2000000000000000d0/)
      gauss_quadrature_3D%point(30,:) = (/0.2000000000000000d0, 0.1000000000000000d0, 0.6000000000000000d0/)
      gauss_quadrature_3D%point(31,:) = (/0.6000000000000000d0, 0.2000000000000000d0, 0.1000000000000000d0/)

      gauss_quadrature_3D%weight(1 ) =  0.1095853407966528d0
      gauss_quadrature_3D%weight(2 ) =  0.0635996491464850d0
      gauss_quadrature_3D%weight(3 ) =  0.0635996491464850d0
      gauss_quadrature_3D%weight(4 ) =  0.0635996491464850d0
      gauss_quadrature_3D%weight(5 ) =  0.0635996491464850d0
      gauss_quadrature_3D%weight(6 ) = -0.3751064406859797d0
      gauss_quadrature_3D%weight(7 ) = -0.3751064406859797d0
      gauss_quadrature_3D%weight(8 ) = -0.3751064406859797d0
      gauss_quadrature_3D%weight(9 ) = -0.3751064406859797d0
      gauss_quadrature_3D%weight(10) =  0.0293485515784412d0
      gauss_quadrature_3D%weight(11) =  0.0293485515784412d0
      gauss_quadrature_3D%weight(12) =  0.0293485515784412d0
      gauss_quadrature_3D%weight(13) =  0.0293485515784412d0
      gauss_quadrature_3D%weight(14) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(15) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(16) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(17) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(18) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(19) =  0.0058201058201058d0
      gauss_quadrature_3D%weight(20) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(21) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(22) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(23) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(24) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(25) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(26) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(27) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(28) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(29) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(30) =  0.1653439153439105d0
      gauss_quadrature_3D%weight(31) =  0.1653439153439105d0

    case(45)

      gauss_quadrature_3D%point(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
      gauss_quadrature_3D%point(2 ,:) = (/0.6175871903000830d0, 0.1274709365666390d0, 0.1274709365666390d0/)
      gauss_quadrature_3D%point(3 ,:) = (/0.1274709365666390d0, 0.1274709365666390d0, 0.1274709365666390d0/)
      gauss_quadrature_3D%point(4 ,:) = (/0.1274709365666390d0, 0.1274709365666390d0, 0.6175871903000830d0/)
      gauss_quadrature_3D%point(5 ,:) = (/0.1274709365666390d0, 0.6175871903000830d0, 0.1274709365666390d0/)
      gauss_quadrature_3D%point(6 ,:) = (/0.9037635088221031d0, 0.0320788303926323d0, 0.0320788303926323d0/)
      gauss_quadrature_3D%point(7 ,:) = (/0.0320788303926323d0, 0.0320788303926323d0, 0.0320788303926323d0/)
      gauss_quadrature_3D%point(8 ,:) = (/0.0320788303926323d0, 0.0320788303926323d0, 0.9037635088221031d0/)
      gauss_quadrature_3D%point(9 ,:) = (/0.0320788303926323d0, 0.9037635088221031d0, 0.0320788303926323d0/)
      gauss_quadrature_3D%point(10,:) = (/0.4502229043567190d0, 0.0497770956432810d0, 0.0497770956432810d0/)
      gauss_quadrature_3D%point(11,:) = (/0.0497770956432810d0, 0.4502229043567190d0, 0.0497770956432810d0/)
      gauss_quadrature_3D%point(12,:) = (/0.0497770956432810d0, 0.0497770956432810d0, 0.4502229043567190d0/)
      gauss_quadrature_3D%point(13,:) = (/0.0497770956432810d0, 0.4502229043567190d0, 0.4502229043567190d0/)
      gauss_quadrature_3D%point(14,:) = (/0.4502229043567190d0, 0.0497770956432810d0, 0.4502229043567190d0/)
      gauss_quadrature_3D%point(15,:) = (/0.4502229043567190d0, 0.4502229043567190d0, 0.0497770956432810d0/)
      gauss_quadrature_3D%point(16,:) = (/0.3162695526014501d0, 0.1837304473985499d0, 0.1837304473985499d0/)
      gauss_quadrature_3D%point(17,:) = (/0.1837304473985499d0, 0.3162695526014501d0, 0.1837304473985499d0/)
      gauss_quadrature_3D%point(18,:) = (/0.1837304473985499d0, 0.1837304473985499d0, 0.3162695526014501d0/)
      gauss_quadrature_3D%point(19,:) = (/0.1837304473985499d0, 0.3162695526014501d0, 0.3162695526014501d0/)
      gauss_quadrature_3D%point(20,:) = (/0.3162695526014501d0, 0.1837304473985499d0, 0.3162695526014501d0/)
      gauss_quadrature_3D%point(21,:) = (/0.3162695526014501d0, 0.3162695526014501d0, 0.1837304473985499d0/)
      gauss_quadrature_3D%point(22,:) = (/0.0229177878448171d0, 0.2319010893971509d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(23,:) = (/0.2319010893971509d0, 0.0229177878448171d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(24,:) = (/0.2319010893971509d0, 0.2319010893971509d0, 0.0229177878448171d0/)
      gauss_quadrature_3D%point(25,:) = (/0.5132800333608811d0, 0.2319010893971509d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(26,:) = (/0.2319010893971509d0, 0.5132800333608811d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(27,:) = (/0.2319010893971509d0, 0.2319010893971509d0, 0.5132800333608811d0/)
      gauss_quadrature_3D%point(28,:) = (/0.2319010893971509d0, 0.0229177878448171d0, 0.5132800333608811d0/)
      gauss_quadrature_3D%point(29,:) = (/0.0229177878448171d0, 0.5132800333608811d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(30,:) = (/0.5132800333608811d0, 0.2319010893971509d0, 0.0229177878448171d0/)
      gauss_quadrature_3D%point(31,:) = (/0.2319010893971509d0, 0.5132800333608811d0, 0.0229177878448171d0/)
      gauss_quadrature_3D%point(32,:) = (/0.0229177878448171d0, 0.2319010893971509d0, 0.5132800333608811d0/)
      gauss_quadrature_3D%point(33,:) = (/0.5132800333608811d0, 0.0229177878448171d0, 0.2319010893971509d0/)
      gauss_quadrature_3D%point(34,:) = (/0.7303134278075384d0, 0.0379700484718286d0, 0.0379700484718286d0/)
      gauss_quadrature_3D%point(35,:) = (/0.0379700484718286d0, 0.7303134278075384d0, 0.0379700484718286d0/)
      gauss_quadrature_3D%point(36,:) = (/0.0379700484718286d0, 0.0379700484718286d0, 0.7303134278075384d0/)
      gauss_quadrature_3D%point(37,:) = (/0.1937464752488044d0, 0.0379700484718286d0, 0.0379700484718286d0/)
      gauss_quadrature_3D%point(38,:) = (/0.0379700484718286d0, 0.1937464752488044d0, 0.0379700484718286d0/)
      gauss_quadrature_3D%point(39,:) = (/0.0379700484718286d0, 0.0379700484718286d0, 0.1937464752488044d0/)
      gauss_quadrature_3D%point(40,:) = (/0.0379700484718286d0, 0.7303134278075384d0, 0.1937464752488044d0/)
      gauss_quadrature_3D%point(41,:) = (/0.7303134278075384d0, 0.1937464752488044d0, 0.0379700484718286d0/)
      gauss_quadrature_3D%point(42,:) = (/0.1937464752488044d0, 0.0379700484718286d0, 0.7303134278075384d0/)
      gauss_quadrature_3D%point(43,:) = (/0.0379700484718286d0, 0.1937464752488044d0, 0.7303134278075384d0/)
      gauss_quadrature_3D%point(44,:) = (/0.7303134278075384d0, 0.0379700484718286d0, 0.1937464752488044d0/)
      gauss_quadrature_3D%point(45,:) = (/0.1937464752488044d0, 0.7303134278075384d0, 0.0379700484718286d0/)

      gauss_quadrature_3D%weight(1 ) = -0.2359620398477557d0
      gauss_quadrature_3D%weight(2 ) =  0.0244878963560562d0
      gauss_quadrature_3D%weight(3 ) =  0.0244878963560562d0
      gauss_quadrature_3D%weight(4 ) =  0.0244878963560562d0
      gauss_quadrature_3D%weight(5 ) =  0.0244878963560562d0
      gauss_quadrature_3D%weight(6 ) =  0.0039485206398261d0
      gauss_quadrature_3D%weight(7 ) =  0.0039485206398261d0
      gauss_quadrature_3D%weight(8 ) =  0.0039485206398261d0
      gauss_quadrature_3D%weight(9 ) =  0.0039485206398261d0
      gauss_quadrature_3D%weight(10) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(11) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(12) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(13) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(14) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(15) =  0.0263055529507371d0
      gauss_quadrature_3D%weight(16) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(17) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(18) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(19) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(20) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(21) =  0.0829803830550589d0
      gauss_quadrature_3D%weight(22) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(23) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(24) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(25) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(26) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(27) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(28) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(29) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(30) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(31) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(32) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(33) =  0.0254426245481023d0
      gauss_quadrature_3D%weight(34) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(35) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(36) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(37) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(38) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(39) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(40) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(41) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(42) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(43) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(44) =  0.0134324384376852d0
      gauss_quadrature_3D%weight(45) =  0.0134324384376852d0


    end select


  end subroutine gauss_quadrature_integral_3D
  

  subroutine gaussian_integral()

    !!!! the Keast Rule -- https://people.sc.fsu.edu/~jburkardt/datasets/quadrature_rules_tet/quadrature_rules_tet.html

    gpoint(1,:)   = (/0.2500000000000000d0,  0.2500000000000000d0,  0.2500000000000000d0/)
    gpoint(2,:)   = (/0.7857142857142857d0,  0.0714285714285714d0,  0.0714285714285714d0/)
    gpoint(3,:)   = (/0.0714285714285714d0,  0.0714285714285714d0,  0.0714285714285714d0/)
    gpoint(4,:)   = (/0.0714285714285714d0,  0.0714285714285714d0,  0.7857142857142857d0/)
    gpoint(5,:)   = (/0.0714285714285714d0,  0.7857142857142857d0,  0.0714285714285714d0/)
    gpoint(6,:)   = (/0.1005964238332008d0,  0.3994035761667992d0,  0.3994035761667992d0/)
    gpoint(7,:)   = (/0.3994035761667992d0,  0.1005964238332008d0,  0.3994035761667992d0/)
    gpoint(8,:)   = (/0.3994035761667992d0,  0.3994035761667992d0,  0.1005964238332008d0/)
    gpoint(9,:)   = (/0.3994035761667992d0,  0.1005964238332008d0,  0.1005964238332008d0/)
    gpoint(10,:)  = (/0.1005964238332008d0,  0.3994035761667992d0,  0.1005964238332008d0/)
    gpoint(11,:)  = (/0.1005964238332008d0,  0.1005964238332008d0,  0.3994035761667992d0/)

    gweight(1)   = -0.0789333333333333d0
    gweight(2)   =  0.0457333333333333d0
    gweight(3)   =  0.0457333333333333d0
    gweight(4)   =  0.0457333333333333d0
    gweight(5)   =  0.0457333333333333d0
    gweight(6)   =  0.1493333333333333d0
    gweight(7)   =  0.1493333333333333d0
    gweight(8)   =  0.1493333333333333d0
    gweight(9)   =  0.1493333333333333d0
    gweight(10)  =  0.1493333333333333d0
    gweight(11)  =  0.1493333333333333d0

end subroutine gaussian_integral




subroutine gaussian_integral5()

  !!!! the Keast Rule -- https://people.sc.fsu.edu/~jburkardt/datasets/quadrature_rules_tet/quadrature_rules_tet.html

    gpoint5(1,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
    gpoint5(2,:) = (/0.5000000000000000d0, 0.1666666666666667d0, 0.1666666666666667d0/)
    gpoint5(3,:) = (/0.1666666666666667d0, 0.1666666666666667d0, 0.1666666666666667d0/)
    gpoint5(4,:) = (/0.1666666666666667d0, 0.1666666666666667d0, 0.5000000000000000d0/)
    gpoint5(5,:) = (/0.1666666666666667d0, 0.5000000000000000d0, 0.1666666666666667d0/)

    gweight5(1) = -0.8000000000000000d0
    gweight5(2) =  0.4500000000000000d0
    gweight5(3) =  0.4500000000000000d0
    gweight5(4) =  0.4500000000000000d0
    gweight5(5) =  0.4500000000000000d0

end subroutine gaussian_integral5

subroutine gaussian_integral10()

    gpoint10(1 ,:) = (/0.5684305841968444d0, 0.1438564719343852d0, 0.1438564719343852d0/)
    gpoint10(2 ,:) = (/0.1438564719343852d0, 0.1438564719343852d0, 0.1438564719343852d0/)
    gpoint10(3 ,:) = (/0.1438564719343852d0, 0.1438564719343852d0, 0.5684305841968444d0/)
    gpoint10(4 ,:) = (/0.1438564719343852d0, 0.5684305841968444d0, 0.1438564719343852d0/)
    gpoint10(5 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
    gpoint10(6 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
    gpoint10(7 ,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint10(8 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
    gpoint10(9 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint10(10,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)

    gweight10(1) = 0.2177650698804054d0
    gweight10(2) = 0.2177650698804054d0
    gweight10(3) = 0.2177650698804054d0
    gweight10(4) = 0.2177650698804054d0
    gweight10(5) = 0.0214899534130631d0
    gweight10(6) = 0.0214899534130631d0
    gweight10(7) = 0.0214899534130631d0
    gweight10(8) = 0.0214899534130631d0
    gweight10(9) = 0.0214899534130631d0
    gweight10(10) = 0.0214899534130631d0

  end subroutine gaussian_integral10

  subroutine gaussian_integral14()

    gpoint14(1 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
    gpoint14(2 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
    gpoint14(3 ,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint14(4 ,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
    gpoint14(5 ,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint14(6 ,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
    gpoint14(7 ,:) = (/0.6984197043243866d0, 0.1005267652252045d0, 0.1005267652252045d0/)
    gpoint14(8 ,:) = (/0.1005267652252045d0, 0.1005267652252045d0, 0.1005267652252045d0/)
    gpoint14(9 ,:) = (/0.1005267652252045d0, 0.1005267652252045d0, 0.6984197043243866d0/)
    gpoint14(10,:) = (/0.1005267652252045d0, 0.6984197043243866d0, 0.1005267652252045d0/)
    gpoint14(11,:) = (/0.0568813795204234d0, 0.3143728734931922d0, 0.3143728734931922d0/)
    gpoint14(12,:) = (/0.3143728734931922d0, 0.3143728734931922d0, 0.3143728734931922d0/)
    gpoint14(13,:) = (/0.3143728734931922d0, 0.3143728734931922d0, 0.0568813795204234d0/)
    gpoint14(14,:) = (/0.3143728734931922d0, 0.0568813795204234d0, 0.3143728734931922d0/)

    gweight14(1 ) = 0.0190476190476190d0
    gweight14(2 ) = 0.0190476190476190d0
    gweight14(3 ) = 0.0190476190476190d0
    gweight14(4 ) = 0.0190476190476190d0
    gweight14(5 ) = 0.0190476190476190d0
    gweight14(6 ) = 0.0190476190476190d0
    gweight14(7 ) = 0.0885898247429807d0
    gweight14(8 ) = 0.0885898247429807d0
    gweight14(9 ) = 0.0885898247429807d0
    gweight14(10) = 0.0885898247429807d0
    gweight14(11) = 0.1328387466855907d0
    gweight14(12) = 0.1328387466855907d0
    gweight14(13) = 0.1328387466855907d0
    gweight14(14) = 0.1328387466855907d0

  end subroutine gaussian_integral14

  subroutine gaussian_integral15()

    gpoint15(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
    gpoint15(2 ,:) = (/0.0000000000000000d0, 0.3333333333333333d0, 0.3333333333333333d0/)
    gpoint15(3 ,:) = (/0.3333333333333333d0, 0.3333333333333333d0, 0.3333333333333333d0/)
    gpoint15(4 ,:) = (/0.3333333333333333d0, 0.3333333333333333d0, 0.0000000000000000d0/)
    gpoint15(5 ,:) = (/0.3333333333333333d0, 0.0000000000000000d0, 0.3333333333333333d0/)
    gpoint15(6 ,:) = (/0.7272727272727273d0, 0.0909090909090909d0, 0.0909090909090909d0/)
    gpoint15(7 ,:) = (/0.0909090909090909d0, 0.0909090909090909d0, 0.0909090909090909d0/)
    gpoint15(8 ,:) = (/0.0909090909090909d0, 0.0909090909090909d0, 0.7272727272727273d0/)
    gpoint15(9 ,:) = (/0.0909090909090909d0, 0.7272727272727273d0, 0.0909090909090909d0/)
    gpoint15(10,:) = (/0.4334498464263357d0, 0.0665501535736643d0, 0.0665501535736643d0/)
    gpoint15(11,:) = (/0.0665501535736643d0, 0.4334498464263357d0, 0.0665501535736643d0/)
    gpoint15(12,:) = (/0.0665501535736643d0, 0.0665501535736643d0, 0.4334498464263357d0/)
    gpoint15(13,:) = (/0.0665501535736643d0, 0.4334498464263357d0, 0.4334498464263357d0/)
    gpoint15(14,:) = (/0.4334498464263357d0, 0.0665501535736643d0, 0.4334498464263357d0/)
    gpoint15(15,:) = (/0.4334498464263357d0, 0.4334498464263357d0, 0.0665501535736643d0/)

    gweight15(1 ) = 0.1817020685825351d0
    gweight15(2 ) = 0.0361607142857143d0
    gweight15(3 ) = 0.0361607142857143d0
    gweight15(4 ) = 0.0361607142857143d0
    gweight15(5 ) = 0.0361607142857143d0
    gweight15(6 ) = 0.0698714945161738d0
    gweight15(7 ) = 0.0698714945161738d0
    gweight15(8 ) = 0.0698714945161738d0
    gweight15(9 ) = 0.0698714945161738d0
    gweight15(10) = 0.0656948493683187d0
    gweight15(11) = 0.0656948493683187d0
    gweight15(12) = 0.0656948493683187d0
    gweight15(13) = 0.0656948493683187d0
    gweight15(14) = 0.0656948493683187d0
    gweight15(15) = 0.0656948493683187d0

  end subroutine gaussian_integral15

  subroutine gaussian_integral24()

    gpoint24(1 ,:) = (/0.3561913862225449d0, 0.2146028712591517d0, 0.2146028712591517d0/)
    gpoint24(2 ,:) = (/0.2146028712591517d0, 0.2146028712591517d0, 0.2146028712591517d0/)
    gpoint24(3 ,:) = (/0.2146028712591517d0, 0.2146028712591517d0, 0.3561913862225449d0/)
    gpoint24(4 ,:) = (/0.2146028712591517d0, 0.3561913862225449d0, 0.2146028712591517d0/)
    gpoint24(5 ,:) = (/0.8779781243961660d0, 0.0406739585346113d0, 0.0406739585346113d0/)
    gpoint24(6 ,:) = (/0.0406739585346113d0, 0.0406739585346113d0, 0.0406739585346113d0/)
    gpoint24(7 ,:) = (/0.0406739585346113d0, 0.0406739585346113d0, 0.8779781243961660d0/)
    gpoint24(8 ,:) = (/0.0406739585346113d0, 0.8779781243961660d0, 0.0406739585346113d0/)
    gpoint24(9 ,:) = (/0.0329863295731731d0, 0.3223378901422757d0, 0.3223378901422757d0/)
    gpoint24(10,:) = (/0.3223378901422757d0, 0.3223378901422757d0, 0.3223378901422757d0/)
    gpoint24(11,:) = (/0.3223378901422757d0, 0.3223378901422757d0, 0.0329863295731731d0/)
    gpoint24(12,:) = (/0.3223378901422757d0, 0.0329863295731731d0, 0.3223378901422757d0/)
    gpoint24(13,:) = (/0.2696723314583159d0, 0.0636610018750175d0, 0.0636610018750175d0/)
    gpoint24(14,:) = (/0.0636610018750175d0, 0.2696723314583159d0, 0.0636610018750175d0/)
    gpoint24(15,:) = (/0.0636610018750175d0, 0.0636610018750175d0, 0.2696723314583159d0/)
    gpoint24(16,:) = (/0.6030056647916491d0, 0.0636610018750175d0, 0.0636610018750175d0/)
    gpoint24(17,:) = (/0.0636610018750175d0, 0.6030056647916491d0, 0.0636610018750175d0/)
    gpoint24(18,:) = (/0.0636610018750175d0, 0.0636610018750175d0, 0.6030056647916491d0/)
    gpoint24(19,:) = (/0.0636610018750175d0, 0.2696723314583159d0, 0.6030056647916491d0/)
    gpoint24(20,:) = (/0.2696723314583159d0, 0.6030056647916491d0, 0.0636610018750175d0/)
    gpoint24(21,:) = (/0.6030056647916491d0, 0.0636610018750175d0, 0.2696723314583159d0/)
    gpoint24(22,:) = (/0.0636610018750175d0, 0.6030056647916491d0, 0.2696723314583159d0/)
    gpoint24(23,:) = (/0.2696723314583159d0, 0.0636610018750175d0, 0.6030056647916491d0/)
    gpoint24(24,:) = (/0.6030056647916491d0, 0.2696723314583159d0, 0.0636610018750175d0/)

    gweight24(1 ) = 0.0399227502581679d0
    gweight24(2 ) = 0.0399227502581679d0
    gweight24(3 ) = 0.0399227502581679d0
    gweight24(4 ) = 0.0399227502581679d0
    gweight24(5 ) = 0.0100772110553207d0
    gweight24(6 ) = 0.0100772110553207d0
    gweight24(7 ) = 0.0100772110553207d0
    gweight24(8 ) = 0.0100772110553207d0
    gweight24(9 ) = 0.0553571815436544d0
    gweight24(10) = 0.0553571815436544d0
    gweight24(11) = 0.0553571815436544d0
    gweight24(12) = 0.0553571815436544d0
    gweight24(13) = 0.0482142857142857d0
    gweight24(14) = 0.0482142857142857d0
    gweight24(15) = 0.0482142857142857d0
    gweight24(16) = 0.0482142857142857d0
    gweight24(17) = 0.0482142857142857d0
    gweight24(18) = 0.0482142857142857d0
    gweight24(19) = 0.0482142857142857d0
    gweight24(20) = 0.0482142857142857d0
    gweight24(21) = 0.0482142857142857d0
    gweight24(22) = 0.0482142857142857d0
    gweight24(23) = 0.0482142857142857d0
    gweight24(24) = 0.0482142857142857d0

  end subroutine gaussian_integral24


  subroutine gaussian_integral31()

    gpoint31(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
    gpoint31(2 ,:) = (/0.7653604230090441d0, 0.0782131923303186d0, 0.0782131923303186d0/)
    gpoint31(3 ,:) = (/0.0782131923303186d0, 0.0782131923303186d0, 0.0782131923303186d0/)
    gpoint31(4 ,:) = (/0.0782131923303186d0, 0.0782131923303186d0, 0.7653604230090441d0/)
    gpoint31(5 ,:) = (/0.0782131923303186d0, 0.7653604230090441d0, 0.0782131923303186d0/)
    gpoint31(6 ,:) = (/0.6344703500082868d0, 0.1218432166639044d0, 0.1218432166639044d0/)
    gpoint31(7 ,:) = (/0.1218432166639044d0, 0.1218432166639044d0, 0.1218432166639044d0/)
    gpoint31(8 ,:) = (/0.1218432166639044d0, 0.1218432166639044d0, 0.6344703500082868d0/)
    gpoint31(9 ,:) = (/0.1218432166639044d0, 0.6344703500082868d0, 0.1218432166639044d0/)
    gpoint31(10,:) = (/0.0023825066607383d0, 0.3325391644464206d0, 0.3325391644464206d0/)
    gpoint31(11,:) = (/0.3325391644464206d0, 0.3325391644464206d0, 0.3325391644464206d0/)
    gpoint31(12,:) = (/0.3325391644464206d0, 0.3325391644464206d0, 0.0023825066607383d0/)
    gpoint31(13,:) = (/0.3325391644464206d0, 0.0023825066607383d0, 0.3325391644464206d0/)
    gpoint31(14,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.5000000000000000d0/)
    gpoint31(15,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
    gpoint31(16,:) = (/0.5000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint31(17,:) = (/0.5000000000000000d0, 0.0000000000000000d0, 0.0000000000000000d0/)
    gpoint31(18,:) = (/0.0000000000000000d0, 0.5000000000000000d0, 0.0000000000000000d0/)
    gpoint31(19,:) = (/0.0000000000000000d0, 0.0000000000000000d0, 0.5000000000000000d0/)
    gpoint31(20,:) = (/0.2000000000000000d0, 0.1000000000000000d0, 0.1000000000000000d0/)
    gpoint31(21,:) = (/0.1000000000000000d0, 0.2000000000000000d0, 0.1000000000000000d0/)
    gpoint31(22,:) = (/0.1000000000000000d0, 0.1000000000000000d0, 0.2000000000000000d0/)
    gpoint31(23,:) = (/0.6000000000000000d0, 0.1000000000000000d0, 0.1000000000000000d0/)
    gpoint31(24,:) = (/0.1000000000000000d0, 0.6000000000000000d0, 0.1000000000000000d0/)
    gpoint31(25,:) = (/0.1000000000000000d0, 0.1000000000000000d0, 0.6000000000000000d0/)
    gpoint31(26,:) = (/0.1000000000000000d0, 0.2000000000000000d0, 0.6000000000000000d0/)
    gpoint31(27,:) = (/0.2000000000000000d0, 0.6000000000000000d0, 0.1000000000000000d0/)
    gpoint31(28,:) = (/0.6000000000000000d0, 0.1000000000000000d0, 0.2000000000000000d0/)
    gpoint31(29,:) = (/0.1000000000000000d0, 0.6000000000000000d0, 0.2000000000000000d0/)
    gpoint31(30,:) = (/0.2000000000000000d0, 0.1000000000000000d0, 0.6000000000000000d0/)
    gpoint31(31,:) = (/0.6000000000000000d0, 0.2000000000000000d0, 0.1000000000000000d0/)

    gweight31(1 ) =  0.1095853407966528d0
    gweight31(2 ) =  0.0635996491464850d0
    gweight31(3 ) =  0.0635996491464850d0
    gweight31(4 ) =  0.0635996491464850d0
    gweight31(5 ) =  0.0635996491464850d0
    gweight31(6 ) = -0.3751064406859797d0
    gweight31(7 ) = -0.3751064406859797d0
    gweight31(8 ) = -0.3751064406859797d0
    gweight31(9 ) = -0.3751064406859797d0
    gweight31(10) =  0.0293485515784412d0
    gweight31(11) =  0.0293485515784412d0
    gweight31(12) =  0.0293485515784412d0
    gweight31(13) =  0.0293485515784412d0
    gweight31(14) =  0.0058201058201058d0
    gweight31(15) =  0.0058201058201058d0
    gweight31(16) =  0.0058201058201058d0
    gweight31(17) =  0.0058201058201058d0
    gweight31(18) =  0.0058201058201058d0
    gweight31(19) =  0.0058201058201058d0
    gweight31(20) =  0.1653439153439105d0
    gweight31(21) =  0.1653439153439105d0
    gweight31(22) =  0.1653439153439105d0
    gweight31(23) =  0.1653439153439105d0
    gweight31(24) =  0.1653439153439105d0
    gweight31(25) =  0.1653439153439105d0
    gweight31(26) =  0.1653439153439105d0
    gweight31(27) =  0.1653439153439105d0
    gweight31(28) =  0.1653439153439105d0
    gweight31(29) =  0.1653439153439105d0
    gweight31(30) =  0.1653439153439105d0
    gweight31(31) =  0.1653439153439105d0

  end subroutine gaussian_integral31

  subroutine gaussian_integral45()

    gpoint45(1 ,:) = (/0.2500000000000000d0, 0.2500000000000000d0, 0.2500000000000000d0/)
    gpoint45(2 ,:) = (/0.6175871903000830d0, 0.1274709365666390d0, 0.1274709365666390d0/)
    gpoint45(3 ,:) = (/0.1274709365666390d0, 0.1274709365666390d0, 0.1274709365666390d0/)
    gpoint45(4 ,:) = (/0.1274709365666390d0, 0.1274709365666390d0, 0.6175871903000830d0/)
    gpoint45(5 ,:) = (/0.1274709365666390d0, 0.6175871903000830d0, 0.1274709365666390d0/)
    gpoint45(6 ,:) = (/0.9037635088221031d0, 0.0320788303926323d0, 0.0320788303926323d0/)
    gpoint45(7 ,:) = (/0.0320788303926323d0, 0.0320788303926323d0, 0.0320788303926323d0/)
    gpoint45(8 ,:) = (/0.0320788303926323d0, 0.0320788303926323d0, 0.9037635088221031d0/)
    gpoint45(9 ,:) = (/0.0320788303926323d0, 0.9037635088221031d0, 0.0320788303926323d0/)
    gpoint45(10,:) = (/0.4502229043567190d0, 0.0497770956432810d0, 0.0497770956432810d0/)
    gpoint45(11,:) = (/0.0497770956432810d0, 0.4502229043567190d0, 0.0497770956432810d0/)
    gpoint45(12,:) = (/0.0497770956432810d0, 0.0497770956432810d0, 0.4502229043567190d0/)
    gpoint45(13,:) = (/0.0497770956432810d0, 0.4502229043567190d0, 0.4502229043567190d0/)
    gpoint45(14,:) = (/0.4502229043567190d0, 0.0497770956432810d0, 0.4502229043567190d0/)
    gpoint45(15,:) = (/0.4502229043567190d0, 0.4502229043567190d0, 0.0497770956432810d0/)
    gpoint45(16,:) = (/0.3162695526014501d0, 0.1837304473985499d0, 0.1837304473985499d0/)
    gpoint45(17,:) = (/0.1837304473985499d0, 0.3162695526014501d0, 0.1837304473985499d0/)
    gpoint45(18,:) = (/0.1837304473985499d0, 0.1837304473985499d0, 0.3162695526014501d0/)
    gpoint45(19,:) = (/0.1837304473985499d0, 0.3162695526014501d0, 0.3162695526014501d0/)
    gpoint45(20,:) = (/0.3162695526014501d0, 0.1837304473985499d0, 0.3162695526014501d0/)
    gpoint45(21,:) = (/0.3162695526014501d0, 0.3162695526014501d0, 0.1837304473985499d0/)
    gpoint45(22,:) = (/0.0229177878448171d0, 0.2319010893971509d0, 0.2319010893971509d0/)
    gpoint45(23,:) = (/0.2319010893971509d0, 0.0229177878448171d0, 0.2319010893971509d0/)
    gpoint45(24,:) = (/0.2319010893971509d0, 0.2319010893971509d0, 0.0229177878448171d0/)
    gpoint45(25,:) = (/0.5132800333608811d0, 0.2319010893971509d0, 0.2319010893971509d0/)
    gpoint45(26,:) = (/0.2319010893971509d0, 0.5132800333608811d0, 0.2319010893971509d0/)
    gpoint45(27,:) = (/0.2319010893971509d0, 0.2319010893971509d0, 0.5132800333608811d0/)
    gpoint45(28,:) = (/0.2319010893971509d0, 0.0229177878448171d0, 0.5132800333608811d0/)
    gpoint45(29,:) = (/0.0229177878448171d0, 0.5132800333608811d0, 0.2319010893971509d0/)
    gpoint45(30,:) = (/0.5132800333608811d0, 0.2319010893971509d0, 0.0229177878448171d0/)
    gpoint45(31,:) = (/0.2319010893971509d0, 0.5132800333608811d0, 0.0229177878448171d0/)
    gpoint45(32,:) = (/0.0229177878448171d0, 0.2319010893971509d0, 0.5132800333608811d0/)
    gpoint45(33,:) = (/0.5132800333608811d0, 0.0229177878448171d0, 0.2319010893971509d0/)
    gpoint45(34,:) = (/0.7303134278075384d0, 0.0379700484718286d0, 0.0379700484718286d0/)
    gpoint45(35,:) = (/0.0379700484718286d0, 0.7303134278075384d0, 0.0379700484718286d0/)
    gpoint45(36,:) = (/0.0379700484718286d0, 0.0379700484718286d0, 0.7303134278075384d0/)
    gpoint45(37,:) = (/0.1937464752488044d0, 0.0379700484718286d0, 0.0379700484718286d0/)
    gpoint45(38,:) = (/0.0379700484718286d0, 0.1937464752488044d0, 0.0379700484718286d0/)
    gpoint45(39,:) = (/0.0379700484718286d0, 0.0379700484718286d0, 0.1937464752488044d0/)
    gpoint45(40,:) = (/0.0379700484718286d0, 0.7303134278075384d0, 0.1937464752488044d0/)
    gpoint45(41,:) = (/0.7303134278075384d0, 0.1937464752488044d0, 0.0379700484718286d0/)
    gpoint45(42,:) = (/0.1937464752488044d0, 0.0379700484718286d0, 0.7303134278075384d0/)
    gpoint45(43,:) = (/0.0379700484718286d0, 0.1937464752488044d0, 0.7303134278075384d0/)
    gpoint45(44,:) = (/0.7303134278075384d0, 0.0379700484718286d0, 0.1937464752488044d0/)
    gpoint45(45,:) = (/0.1937464752488044d0, 0.7303134278075384d0, 0.0379700484718286d0/)

    gweight45(1 ) = -0.2359620398477557d0
    gweight45(2 ) =  0.0244878963560562d0
    gweight45(3 ) =  0.0244878963560562d0
    gweight45(4 ) =  0.0244878963560562d0
    gweight45(5 ) =  0.0244878963560562d0
    gweight45(6 ) =  0.0039485206398261d0
    gweight45(7 ) =  0.0039485206398261d0
    gweight45(8 ) =  0.0039485206398261d0
    gweight45(9 ) =  0.0039485206398261d0
    gweight45(10) =  0.0263055529507371d0
    gweight45(11) =  0.0263055529507371d0
    gweight45(12) =  0.0263055529507371d0
    gweight45(13) =  0.0263055529507371d0
    gweight45(14) =  0.0263055529507371d0
    gweight45(15) =  0.0263055529507371d0
    gweight45(16) =  0.0829803830550589d0
    gweight45(17) =  0.0829803830550589d0
    gweight45(18) =  0.0829803830550589d0
    gweight45(19) =  0.0829803830550589d0
    gweight45(20) =  0.0829803830550589d0
    gweight45(21) =  0.0829803830550589d0
    gweight45(22) =  0.0254426245481023d0
    gweight45(23) =  0.0254426245481023d0
    gweight45(24) =  0.0254426245481023d0
    gweight45(25) =  0.0254426245481023d0
    gweight45(26) =  0.0254426245481023d0
    gweight45(27) =  0.0254426245481023d0
    gweight45(28) =  0.0254426245481023d0
    gweight45(29) =  0.0254426245481023d0
    gweight45(30) =  0.0254426245481023d0
    gweight45(31) =  0.0254426245481023d0
    gweight45(32) =  0.0254426245481023d0
    gweight45(33) =  0.0254426245481023d0
    gweight45(34) =  0.0134324384376852d0
    gweight45(35) =  0.0134324384376852d0
    gweight45(36) =  0.0134324384376852d0
    gweight45(37) =  0.0134324384376852d0
    gweight45(38) =  0.0134324384376852d0
    gweight45(39) =  0.0134324384376852d0
    gweight45(40) =  0.0134324384376852d0
    gweight45(41) =  0.0134324384376852d0
    gweight45(42) =  0.0134324384376852d0
    gweight45(43) =  0.0134324384376852d0
    gweight45(44) =  0.0134324384376852d0
    gweight45(45) =  0.0134324384376852d0

  end subroutine gaussian_integral45



subroutine local_nodes()

  localpoint(1, :) = (/0.0d0,0.0d0,0.0d0/)
  localpoint(2, :) = (/1.0d0,0.0d0,0.0d0/)
  localpoint(3, :) = (/0.0d0,1.0d0,0.0d0/)
  localpoint(4, :) = (/0.0d0,0.0d0,1.0d0/)
  localpoint(5, :) = (/0.5d0,0.0d0,0.0d0/)
  localpoint(6, :) = (/0.5d0,0.5d0,0.0d0/)
  localpoint(7, :) = (/0.0d0,0.5d0,0.0d0/)
  localpoint(8, :) = (/0.0d0,0.0d0,0.5d0/)
  localpoint(9, :) = (/0.5d0,0.0d0,0.5d0/)
  localpoint(10,:) = (/0.0d0,0.5d0,0.5d0/)

end subroutine local_nodes

  subroutine basis_p2(list)

    double precision,dimension(:),intent(in) :: list
    ! double precision,dimension(1:10) :: phi_p2
    
    phi_p2(1) =(1.0d0-list(1)-list(2)-list(3))*(1.0d0-2.0d0*list(1)-2.0d0*list(2)-2.0d0*list(3))  !!! 2(1-x-y-z)(1/2-x-y-z)
    phi_p2(2) =2.0d0*list(1)*(list(1)-0.5d0)                                                      !!! 2x(x-1/2)
    phi_p2(3) =2.0d0*list(2)*(list(2)-0.5d0)                                                      !!! 2y(y-1/2)
    phi_p2(4) =2.0d0*list(3)*(list(3)-0.5d0)                                                      !!! 2z(z-1/2)
    phi_p2(5) =4.0d0*list(1)*(1.0d0-list(1)-list(2)-list(3))                                      !!! 4x(2-x-y-z)
    phi_p2(6) =4.0d0*list(1)*list(2)                                                              !!! 4xy
    phi_p2(7) =4.0d0*list(2)*(1.0d0-list(1)-list(2)-list(3))                                      !!! 4y(2-x-y-z)
    phi_p2(8) =4.0d0*list(3)*(1.0d0-list(1)-list(2)-list(3))                                      !!! 4z(2-x-y-z)
    phi_p2(9) =4.0d0*list(1)*list(3)                                                              !!! 4xz
    phi_p2(10)=4.0d0*list(2)*list(3)                                                              !!! 4yz

  end subroutine basis_p2

subroutine basis_p2_del(list)

    double precision,dimension(:),intent(in) :: list
    ! double precision,dimension(1:10,1:3) :: phi_p2_del

    phi_p2_del(1,1:3) =(/-3.0d0+4.0d0*list(1)+4.0d0*list(2)+4.0d0*list(3),-3.0d0+4.0d0*list(1)+4.0d0*list(2)+4.0d0*list(3),&
                         -3.0d0+4.0d0*list(1)+4.0d0*list(2)+4.0d0*list(3)/)
    phi_p2_del(2,1:3) =(/4.0d0*list(1)-1.0d0,0.0d0,0.0d0/)
    phi_p2_del(3,1:3) =(/0.0d0,4.0d0*list(2)-1.0d0,0.0d0/)
    phi_p2_del(4,1:3) =(/0.0d0,0.0d0,4.0d0*list(3)-1.0d0/)
    phi_p2_del(5,1:3) =(/4.0d0*(1.0d0-2.0d0*list(1)-list(2)-list(3)),-4.0d0*list(1),-4.0d0*list(1)/)
    phi_p2_del(6,1:3) =(/4.0d0*list(2),4.0d0*list(1),0.0d0/)
    phi_p2_del(7,1:3) =(/-4.0d0*list(2),4.0d0*(1.0d0-list(1)-2.0d0*list(2)-list(3)),-4.0d0*list(2)/)
    phi_p2_del(8,1:3) =(/-4.0d0*list(3),-4.0d0*list(3),4.0d0*(1.0d0-list(1)-list(2)-2.0d0*list(3))/)
    phi_p2_del(9,1:3) =(/4.0d0*list(3),0.0d0,4.0d0*list(1)/)
    phi_p2_del(10,1:3)=(/0.0d0,4.0d0*list(3),4.0d0*list(2)/)
    
end subroutine basis_p2_del

subroutine basis_p3(list)

  double precision,dimension(:) :: list
  ! double precision,dimension(1:20) :: phi_p3
  
phi_p3(1) =9.0d0/2.0d0*(1.0d0-list(1)-list(2)-list(3))*(2.0d0/3.0d0-list(1)-list(2)-list(3))*(1.0d0/3.0d0-list(1)-list(2)-list(3))   !!! 9/2*(1-x-y-z)(2/3-x-y-z)(1/3-x-y-z)
phi_p3(2) =9.0d0/2.0d0*list(1)*(list(1)-1.0d0/3.0d0)*(list(1)-2.0d0/3.0d0)                                                           !!! 9/2*x(x-1/3)(x-2/3)
phi_p3(3) =9.0d0/2.0d0*list(2)*(list(2)-1.0d0/3.0d0)*(list(2)-2.0d0/3.0d0)                                                           !!! 9/2*y(y-1/3)(y-2/3)
phi_p3(4) =9.0d0/2.0d0*list(3)*(list(3)-1.0d0/3.0d0)*(list(3)-2.0d0/3.0d0)                                                           !!! 9/2*z(z-1/3)(z-2/3)
phi_p3(5) =27.0d0/2.0d0*list(1)*(1.0d0-list(1)-list(2)-list(3))*(2.0d0/3.0d0-list(1)-list(2)-list(3))                                !!! 27/2*x(1-x-y-z)(2/3-x-y-z)
phi_p3(6) =27.0d0/2.0d0*list(1)*(1.0d0-list(1)-list(2)-list(3))*(list(1)-1.0d0/3.0d0)                                                !!! 27/2*x(1-x-y-z)(x-1/3)
phi_p3(7) =27.0d0/2.0d0*list(1)*(list(1)-1.0d0/3.0d0)*list(2)                                                                        !!! 27/2*x(x-1/3)y
phi_p3(8) =27.0d0/2.0d0*list(1)*list(2)*(list(2)-1.0d0/3.0d0)                                                                        !!! 27/2*xy(y-1/3)
phi_p3(9) =27.0d0/2.0d0*list(2)*(1.0d0-list(1)-list(2)-list(3))*(list(2)-1.0d0/3.0d0)                                                !!! 27/2*y(1-x-y-z)(y-1/3)
phi_p3(10)=27.0d0/2.0d0*list(2)*(1.0d0-list(1)-list(2)-list(3))*(2.0d0/3.0d0-list(1)-list(2)-list(3))                                !!! 27/2*y(1-x-y-z)(2/3-x-y-z)
phi_p3(11)=27.0d0/2.0d0*list(3)*(1.0d0-list(1)-list(2)-list(3))*(2.0d0/3.0d0-list(1)-list(2)-list(3))                                !!! 27/2*z(1-x-y-z)(2/3-x-y-z)
phi_p3(12)=27.0d0/2.0d0*list(3)*(1.0d0-list(1)-list(2)-list(3))*(list(3)-1.0d0/3.0d0)                                                !!! 27/2*z(1-x-y-z)(z-1/3)
phi_p3(13)=27.0d0/2.0d0*list(1)*list(3)*(list(1)-1.0d0/3.0d0)                                                                        !!! 27/2*xz(x-1/3)
phi_p3(14)=27.0d0/2.0d0*list(1)*list(3)*(list(3)-1.0d0/3.0d0)                                                                        !!! 27/2*xz(z-1/3)
phi_p3(15)=27.0d0/2.0d0*list(2)*list(3)*(list(2)-1.0d0/3.0d0)                                                                        !!! 27/2*yz(y-1/3)
phi_p3(16)=27.0d0/2.0d0*list(2)*list(3)*(list(3)-1.0d0/3.0d0)                                                                        !!! 27/2*xz(z-1/3)
phi_p3(17)=27.0d0*list(1)*list(2)*list(3)                                                                                            !!! 27*xyz
phi_p3(18)=27.0d0*list(2)*list(3)*(1.0d0-list(1)-list(2)-list(3))                                                                    !!! 27*yz(1-x-y-z)
phi_p3(19)=27.0d0*list(1)*list(3)*(1.0d0-list(1)-list(2)-list(3))                                                                    !!! 27*xz(1-x-y-z)
phi_p3(20)=27.0d0*list(1)*list(2)*(1.0d0-list(1)-list(2)-list(3))                                                                    !!! 27*xy(1-x-y-z)

end subroutine basis_p3



subroutine basis_p3_del(list)

  double precision,dimension(:) :: list
  ! double precision,dimension(1:20,1:3) :: phi_p3_del

phi_p3_del(1,1:3) =(/-(9.0d0*(list(1)+list(2)+list(3))*(3.0d0*(list(1)+list(2)+list(3))-4.0d0)+11.0d0)/2.0d0,&
                -(9.0d0*(list(1)+list(2)+list(3))*(3.0d0*(list(1)+list(2)+list(3))-4.0d0)+11.0d0)/2.0d0,&
                -(9.0d0*(list(1)+list(2)+list(3))*(3.0d0*(list(1)+list(2)+list(3))-4.0d0)+11.0d0)/2.0d0/)

phi_p3_del(2,1:3) =(/(27.0d0*list(1)**2-18.0d0*list(1)+2.0d0)/2.0d0,0.0d0,0.0d0/)
phi_p3_del(3,1:3) =(/0.0d0,(27.0d0*list(2)**2-18.0d0*list(2)+2.0d0)/2.0d0,0.0d0/)
phi_p3_del(4,1:3) =(/0.0d0,0.0d0,(27.0d0*list(3)**2-18.0d0*list(3)+2.0d0)/2.0d0/)

phi_p3_del(5,1:3) =(/(81.0d0*list(1)**2+(108.0d0*list(2)+108.0d0*list(3)-90.0d0)*list(1)+27.0d0*list(2)**2+27.0d0*list(3)**2+&
54.0d0*list(2)*list(3)-45.0d0*list(2)-45.0d0*list(3)+18.0d0)/2.0d0,1.0d0/2.0d0*9.0d0*list(1)*(6.0d0*(list(1)+list(2)+list(3))-&
5.0d0),1.0d0/2.0d0*9.0d0*list(1)*(6.0d0*(list(1)+list(2)+list(3))-5.0d0)/)

phi_p3_del(6,1:3) =(/-9.0d0/2.0d0*(9.0d0*list(1)**2+(6.0d0*list(2)+6.0d0*list(3)-8.0d0)*list(1)-list(2)-list(3)+1.0d0),-27.0d0/&
2.0d0*list(1)*(list(1)-1.0d0/3.0d0),-27.0d0/2.0d0*list(1)*(list(1)-1.0d0/3.0d0)/)

phi_p3_del(7,1:3) =(/(6.0d0*list(1)-1.0d0)*9.0d0*list(2)/2.0d0,27.0d0/2.0d0*list(1)*(list(1)-1.0d0/3.0d0),0.0d0/)
phi_p3_del(8,1:3) =(/27.0d0/2.0d0*list(2)*(list(2)-1.0d0/3.0d0),(6.0d0*list(2)-1.0d0)*9.0d0*list(1)/2.0d0,0.0d0/)

phi_p3_del(9,1:3) =(/-27.0d0/2.0d0*list(2)*(list(2)-1.0d0/3.0d0),-9.0d0/2.0d0*(9.0d0*list(2)**2+(6.0d0*list(1)+6.0d0*list(3)-&
8.0d0)*list(2)-list(1)-list(3)+1.0d0),-27.0d0/2.0d0*list(2)*(list(2)-1.0d0/3.0d0)/)

phi_p3_del(10,1:3)=(/1.0d0/2.0d0*9.0d0*list(2)*(6.0d0*(list(1)+list(2)+list(3))-5.0d0),(81.0d0*list(2)**2+(108.0d0*list(1)+&
108.0d0*list(3)-90.0d0)*list(2)+27.0d0*list(1)**2+27.0d0*list(3)**2+54.0d0*list(1)*list(3)-45.0d0*list(1)-45.0d0*list(3)+18.0d0)&
/2.0d0,1.0d0/2.0d0*9.0d0*list(2)*(6.0d0*(list(1)+list(2)+list(3))-5.0d0)/)

phi_p3_del(11,1:3)=(/1.0d0/2.0d0*9.0d0*list(3)*(6.0d0*(list(1)+list(2)+list(3))-5.0d0),1.0d0/2.0d0*9.0d0*list(3)*(6.0d0*(list(1)&
+list(2)+list(3))-5.0d0),(81.0d0*list(3)**2+(108.0d0*list(2)+108.0d0*list(1)-90.0d0)*list(3)+27.0d0*list(2)**2+27.0d0*list(1)**2+&
54.0d0*list(2)*list(1)-45.0d0*list(2)-45.0d0*list(1)+18.0d0)/2.0d0/)

phi_p3_del(12,1:3)=(/-27.0d0/2.0d0*list(3)*(list(3)-1.0d0/3.0d0),-27.0d0/2.0d0*list(3)*(list(3)-1.0d0/3.0d0),-9.0d0/2.0d0*(9.0d0&
*list(3)**2+(6.0d0*list(2)+6.0d0*list(1)-8.0d0)*list(3)-list(2)-list(1)+1.0d0)/)

phi_p3_del(13,1:3)=(/(6.0d0*list(1)-1.0d0)*9.0d0*list(3)/2.0d0,0.0d0,27.0d0/2.0d0*list(1)*(list(1)-1.0d0/3.0d0)/)
phi_p3_del(14,1:3)=(/27.0d0/2.0d0*list(3)*(list(3)-1.0d0/3.0d0),0.0d0,(6.0d0*list(3)-1.0d0)*9.0d0*list(1)/2.0d0/)
phi_p3_del(15,1:3)=(/0.0d0,(6.0d0*list(2)-1.0d0)*9.0d0*list(3)/2.0d0,27.0d0/2.0d0*list(2)*(list(2)-1.0d0/3.0d0)/)
phi_p3_del(16,1:3)=(/0.0d0,27.0d0/2.0d0*list(3)*(list(3)-1.0d0/3.0d0),(6.0d0*list(3)-1.0d0)*9.0d0*list(2)/2.0d0/)
phi_p3_del(17,1:3)=(/27.0d0*list(2)*list(3),27.0d0*list(1)*list(3),27.0d0*list(1)*list(2)/)

phi_p3_del(18,1:3)=(/-27.0d0*list(2)*list(3),27.0d0*list(3)*((1.0d0-list(1)-list(2)-list(3))-list(2)),&
27.0d0*list(2)*((1.0d0-list(1)-list(2)-list(3))-list(3))/)

phi_p3_del(19,1:3)=(/27.0d0*list(3)*((1.0d0-list(1)-list(2)-list(3))-list(1)),-27.0d0*list(1)*list(3),&
27.0d0*list(1)*((1.0d0-list(1)-list(2)-list(3))-list(3))/)

phi_p3_del(20,1:3)=(/27.0d0*list(2)*((1.0d0-list(1)-list(2)-list(3))-list(1)),27.0d0*list(1)*((1.0d0-&
list(1)-list(2)-list(3))-list(2)),-27.0d0*list(1)*list(2)/)
  
end subroutine basis_p3_del

subroutine mass_mat()

    p1_matrix(1,:) =  (/1.0d0/60.0d0,1.0d0/120.0d0,1.0d0/120.0d0,1.0d0/120.0d0/)
    p1_matrix(2,:) =  (/1.0d0/120.0d0,1.0d0/60.0d0,1.0d0/120.0d0,1.0d0/120.0d0/)
    p1_matrix(3,:) =  (/1.0d0/120.0d0,1.0d0/120,1.0d0/60.0d0,1.0d0/120.0d0/)
    p1_matrix(4,:) =  (/1.0d0/120.0d0,1.0d0/120,1.0d0/120.0d0,1/60.0d0/)


    p2_matrix(1,:)  =  (/1.0d0/420.0d0,1.0d0/2520.0d0,1.0d0/2520.0d0,1.0d0/2520.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,&
                             -1.0d0/630.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/420.0d0/)
    p2_matrix(2,:)  =  (/1.0d0/2520.0d0,1.0d0/420.0d0,1.0d0/2520.0d0,1.0d0/2520.0d0,-1.0d0/630.0d0,-1.0d0/630.0d0,&
                             -1.0d0/420.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0/)
    p2_matrix(3,:)  =  (/1.0d0/2520.0d0,1.0d0/2520.0d0,1.0d0/420.0d0,1.0d0/2520.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,&
                             -1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0/)
    p2_matrix(4,:)  =  (/1.0d0/2520.0d0,1.0d0/2520.0d0,1.0d0/2520.0d0,1.0d0/420.0d0,-1.0d0/420.0d0,-1.0d0/420.0d0,&
                             -1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/630.0d0,-1.0d0/630.0d0/)
    p2_matrix(5,:)  =  (/-1.0d0/630.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/420.0d0,4.0d0/315.0d0,2.0d0/315.0d0,&
                               2.0d0/315.0d0,2.0d0/315.0d0,2.0d0/315.0d0,1.0d0/315.0d0/)
    p2_matrix(6,:)  =  (/-1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,2.0d0/315.0d0,4.0d0/315.0d0,&
                               2.0d0/315.0d0,1.0d0/315.0d0,2.0d0/315.0d0,2.0d0/315.0d0/)
    p2_matrix(7,:)  =  (/-1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,2.0d0/315.0d0,2.0d0/315.0d0,&
                               4.0d0/315.0d0,2.0d0/315.0d0,1.0d0/315.0d0,2.0d0/315.0d0/)
    p2_matrix(8,:)  =  (/-1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,2.0d0/315.0d0,1.0d0/315.0d0,&
                               2.0d0/315.0d0,4.0d0/315.0d0,2.0d0/315.0d0,2.0d0/315.0d0/)
    p2_matrix(9,:)  =  (/-1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,2.0d0/315.0d0,2.0d0/315.0d0,&
                               1.0d0/315.0d0,2.0d0/315.0d0,4.0d0/315.0d0,2.0d0/315.0d0/)
    p2_matrix(10,:) =  (/-1.0d0/420.0d0,-1.0d0/420.0d0,-1.0d0/630.0d0,-1.0d0/630.0d0,1.0d0/315.0d0,2.0d0/315.0d0,&
                               2.0d0/315.0d0,2.0d0/315.0d0,2.0d0/315.0d0,4.0d0/315.0d0/)


    p3_matrix(1,:) =(/ 1.0d0/1680.0d0,  1.0d0/13440.0d0, 1.0d0/13440.0d0, 1.0d0/13440.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,&
    1.0d0/8960.0d0,   1.0d0/8960.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0, &
      1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  3.0d0/2240.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0 /)
    p3_matrix(2,:) =(/ 1.0d0/13440.0d0, 1.0d0/1680.0d0,  1.0d0/13440.0d0, 1.0d0/13440.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0,&
    -1.0d0/2240.0d0,   1.0d0/4480.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0, -1.0d0/2240.0d0, &
      1.0d0/4480.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  3.0d0/4480.0d0,  3.0d0/2240.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0 /)
    p3_matrix(3,:) =(/ 1.0d0/13440.0d0, 1.0d0/13440.0d0, 1.0d0/1680.0d0,  1.0d0/13440.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,&
    1.0d0/4480.0d0,  -1.0d0/2240.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0, &
      1.0d0/8960.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/2240.0d0,  3.0d0/4480.0d0 /)
    p3_matrix(4,:) =(/ 1.0d0/13440.0d0, 1.0d0/13440.0d0, 1.0d0/13440.0d0, 1.0d0/1680.0d0,   1.0d0/8960.0d0,  1.0d0/8960.0d0,&
    1.0d0/8960.0d0,   1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0, &
    -1.0d0/2240.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/2240.0d0 /)
    p3_matrix(5,:) =(/-1.0d0/2240.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,   9.0d0/2240.0d0, -9.0d0/4480.0d0,&
    -9.0d0/8960.0d0,   0.0d0,          -9.0d0/8960.0d0,  9.0d0/4480.0d0,  9.0d0/4480.0d0, -9.0d0/8960.0d0, -9.0d0/8960.0d0, &
      0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0          /)
    p3_matrix(6,:) =(/ 1.0d0/4480.0d0, -1.0d0/2240.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  -9.0d0/4480.0d0,  9.0d0/2240.0d0,&
    9.0d0/4480.0d0,  -9.0d0/8960.0d0,  0.0d0,          -9.0d0/8960.0d0, -9.0d0/8960.0d0,  0.0d0,           9.0d0/4480.0d0, &
    -9.0d0/8960.0d0,  0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0,           0.0d0          /)
    p3_matrix(7,:) =(/ 1.0d0/8960.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0,  -9.0d0/8960.0d0,  9.0d0/4480.0d0,&
    9.0d0/2240.0d0,  -9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,           0.0d0,           9.0d0/4480.0d0, &
    -9.0d0/8960.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0,           0.0d0          /)
    p3_matrix(8,:) =(/ 1.0d0/8960.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0,  1.0d0/8960.0d0,   0.0d0,          -9.0d0/8960.0d0,&
    -9.0d0/4480.0d0,   9.0d0/2240.0d0,  9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,          -9.0d0/8960.0d0, &
      0.0d0,           9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0          /)
    p3_matrix(9,:) =(/ 1.0d0/4480.0d0,  1.0d0/8960.0d0, -1.0d0/2240.0d0,  1.0d0/8960.0d0,  -9.0d0/8960.0d0,   0.0d0,         &
    -9.0d0/8960.0d0,   9.0d0/4480.0d0,  9.0d0/2240.0d0, -9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,          &
      0.0d0,           9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0          /)
    p3_matrix(10,:)=(/-1.0d0/2240.0d0,  1.0d0/8960.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0,   9.0d0/4480.0d0, -9.0d0/8960.0d0,&
    0.0d0,           -9.0d0/8960.0d0, -9.0d0/4480.0d0,  9.0d0/2240.0d0,  9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,          &
      0.0d0,          -9.0d0/8960.0d0,  0.0d0,          -9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0          /)

    p3_matrix(11,:)=(/-1.0d0/2240.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/4480.0d0,   9.0d0/4480.0d0, -9.0d0/8960.0d0,&
    0.0d0,            0.0d0,          -9.0d0/8960.0d0,  9.0d0/4480.0d0,  9.0d0/2240.0d0, -9.0d0/4480.0d0,  0.0d0,          &
    -9.0d0/8960.0d0,  0.0d0,          -9.0d0/8960.0d0, -9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0          /)
    p3_matrix(12,:)=(/ 1.0d0/4480.0d0,  1.0d0/8960.0d0,  1.0d0/8960.0d0, -1.0d0/2240.0d0,  -9.0d0/8960.0d0,  0.0d0,         &
    0.0d0,            0.0d0,           0.0d0,          -9.0d0/8960.0d0, -9.0d0/4480.0d0,  9.0d0/2240.0d0, -9.0d0/8960.0d0, &
      9.0d0/4480.0d0, -9.0d0/8960.0d0,  9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0 /)
    p3_matrix(13,:)=(/ 1.0d0/8960.0d0, -1.0d0/2240.0d0,  1.0d0/8960.0d0,  1.0d0/4480.0d0,  -9.0d0/8960.0d0,  9.0d0/4480.0d0,&
    9.0d0/4480.0d0,  -9.0d0/8960.0d0,  0.0d0,           0.0d0,           0.0d0,          -9.0d0/8960.0d0,  9.0d0/2240.0d0, &
    -9.0d0/4480.0d0,  0.0d0,          -9.0d0/8960.0d0,  0.0d0,          -9.0d0/4480.0d0,  0.0d0,           0.0d0          /)
    p3_matrix(14,:)=(/ 1.0d0/8960.0d0,  1.0d0/4480.0d0,  1.0d0/8960.0d0, -1.0d0/2240.0d0,   0.0d0,          -9.0d0/8960.0d0,&
    -9.0d0/8960.0d0,   0.0d0,           0.0d0,           0.0d0,          -9.0d0/8960.0d0,  9.0d0/4480.0d0, -9.0d0/4480.0d0, &
      9.0d0/2240.0d0, -9.0d0/8960.0d0,  9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0 /)
    p3_matrix(15,:)=(/ 1.0d0/8960.0d0,  1.0d0/8960.0d0, -1.0d0/2240.0d0,  1.0d0/4480.0d0,   0.0d0,           0.0d0,         &
    -9.0d0/8960.0d0,   9.0d0/4480.0d0,  9.0d0/4480.0d0, -9.0d0/8960.0d0,  0.0d0,          -9.0d0/8960.0d0,  0.0d0,          &
    -9.0d0/8960.0d0,  9.0d0/2240.0d0, -9.0d0/4480.0d0,  0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0          /)
    p3_matrix(16,:)=(/ 1.0d0/8960.0d0,  1.0d0/8960.0d0,  1.0d0/4480.0d0, -1.0d0/2240.0d0,   0.0d0,           0.0d0,         &
    0.0d0,           -9.0d0/8960.0d0, -9.0d0/8960.0d0,  0.0d0,          -9.0d0/8960.0d0,  9.0d0/4480.0d0, -9.0d0/8960.0d0, &
      9.0d0/4480.0d0, -9.0d0/4480.0d0,  9.0d0/2240.0d0,  0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0 /)
    p3_matrix(17,:)=(/ 3.0d0/2240.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  -9.0d0/4480.0d0,  0.0d0,         &
    0.0d0,            0.0d0,           0.0d0,          -9.0d0/4480.0d0, -9.0d0/4480.0d0,  0.0d0,           0.0d0,          &
      0.0d0,           0.0d0,           0.0d0,           9.0d0/560.0d0,   9.0d0/1120.0d0,  9.0d0/1120.0d0,  9.0d0/1120.0d0 /)
    p3_matrix(18,:)=(/ 3.0d0/4480.0d0,  3.0d0/2240.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,   0.0d0,          -9.0d0/4480.0d0,&
    -9.0d0/4480.0d0,   0.0d0,           0.0d0,           0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0, &
      0.0d0,           0.0d0,           0.0d0,           9.0d0/1120.0d0,  9.0d0/560.0d0,   9.0d0/1120.0d0,  9.0d0/1120.0d0 /)
    p3_matrix(19,:)=(/ 3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/2240.0d0,  3.0d0/4480.0d0,   0.0d0,           0.0d0,         &
    0.0d0,           -9.0d0/4480.0d0, -9.0d0/4480.0d0,  0.0d0,           0.0d0,           0.0d0,           0.0d0,          &
      0.0d0,          -9.0d0/4480.0d0,  0.0d0,           9.0d0/1120.0d0,  9.0d0/1120.0d0,  9.0d0/560.0d0,   9.0d0/1120.0d0 /)
    p3_matrix(20,:)=(/ 3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/4480.0d0,  3.0d0/2240.0d0,   0.0d0,           0.0d0,         &
    0.0d0,            0.0d0,           0.0d0,           0.0d0,           0.0d0,          -9.0d0/4480.0d0,  0.0d0,          &
    -9.0d0/4480.0d0,  0.0d0,          -9.0d0/4480.0d0,  9.0d0/1120.0d0,  9.0d0/1120.0d0,  9.0d0/1120.0d0,  9.0d0/560.0d0  /)
 

end subroutine mass_mat




subroutine set_higher_degree_polynomials(Nnn,Nee,Nlocal,point,ele,color,color_element,Nbc,Bc,name,dgr_fem)
  !!!!!!!!!!!!!!!!!
  !!! only compute p2/p3 on the unit-cell mesh
  !!!!!!!!!!!!!!!!!
  integer,intent(out) :: Nnn,Nee
  integer,intent(inout) :: Nlocal
  double precision,dimension(:,:),allocatable,intent(inout) :: point
  integer,dimension(:,:),allocatable,intent(inout) :: ele
  integer,dimension(:),allocatable,intent(inout) :: color,color_element
  integer,intent(inout) :: Nbc
  integer,dimension(:),allocatable,intent(out) :: BC
  character(len=*), intent(in) :: name,dgr_fem


  integer,allocatable :: i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3
  double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
  integer,dimension(:,:),allocatable :: edge0,face0
  double precision,dimension(:,:),allocatable :: point0,pointe0
  integer,dimension(:),allocatable :: color0,colore0,color00
  double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz

  integer :: Ng0_pbc,Ne_pbc,Nn0_pbc
  integer,dimension(:),allocatable :: edge0_pbc,ele_pbc
  double precision,dimension(:,:),allocatable :: point0_pbc

  integer,dimension(:),allocatable :: perm,temp_perm,invperm
  integer,allocatable :: nb_perm

  allocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
  allocate(x_min,x_max,y_min,y_max,z_min,z_max)
  allocate(nb_perm)

  open(10,file=trim(name)//'_unitcell.1.edge',status='old')
  read (10,*) Ng0
  allocate(edge0(1:Ng0,1:2))
  do i=1,Ng0
      read(10,*) dummy0,edge1,edge2
      edge0(i,1)=edge1+1
      edge0(i,2)=edge2+1
  enddo
  close(10)


  open(10,file=trim(name)//'_unitcell.1.node',status='old')
  read(10,*) Nn0
  allocate(point0(1:Nn0,1:3))
  allocate(color00(1:Nn0))
  do i=1,Nn0
      read(10,*) dummy0, point0(i,1), point0(i,2), point0(i,3), color00(i)
  enddo
  close(10)


  open(10,file=trim(name)//'_unitcell.1.ele',status='old')
  read(10,*) Nee
  allocate(ele(1:Nee,1:Nlocal))
  do i=1,Nee
  read(10,*) dummy0,g01,g02,g03,g04
  ele(i,1)=g01+1
  ele(i,2)=g02+1
  ele(i,3)=g03+1
  ele(i,4)=g04+1
  end do
  close(10)


  open(10,file=trim(name)//'_unitcell.1.face',status='old')
  read (10,*) Nf0
  allocate(face0(1:Nf0,1:3))
  do i=1,Nf0
      read(10,*) dummy0,face1,face2,face3
      face0(i,1)=face1+1
      face0(i,2)=face2+1
      face0(i,3)=face3+1
  enddo
  close(10)



  x_min = minval(point0(:,1))
  x_max = maxval(point0(:,1))
  y_min = minval(point0(:,2))
  y_max = maxval(point0(:,2))
  z_min = minval(point0(:,3))
  z_max = maxval(point0(:,3))






  if (dgr_fem=='p2') then

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! p2 !!!!!!!!!!!!!!!!!!!! !!! Could be accelerated by MPI or CUDA
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 

    allocate(pointe0(1:Ng0,1:3))
    allocate(colore0(1:Ng0))
    ! allocate(colore_face(1:Ng))


    colore0(:)=0
    ! colore_face0(:)=0


    do i=1,Ng0
        pointe0(i,1)=(point0(edge0(i,1),1)+point0(edge0(i,2),1))/2.0d0
        pointe0(i,2)=(point0(edge0(i,1),2)+point0(edge0(i,2),2))/2.0d0
        pointe0(i,3)=(point0(edge0(i,1),3)+point0(edge0(i,2),3))/2.0d0

        ! if ((color0(edge0(i,1))==111).and.(color0(edge0(i,2))==111)) then

        !     if ((abs(pointe0(i,1)-x_min)<1.0d-5).or.(abs(pointe0(i,1)-x_max)<1.0d-5).or.(abs(pointe0(i,2)-y_min)<1.0d-5).or.&
        !         (abs(pointe0(i,2)-y_max)<1.0d-5).or.(abs(pointe0(i,3)-z_min)<1.0d-5).or.(abs(pointe0(i,3)-z_max)<1.0d-5)) then

        !             colore0(i)=111

        !     end if
        
        ! else if ((color0(edge0(i,1))==1).and.(color0(edge0(i,2))==1)) then

        !   colore0(i)=1

        ! end if
    
    enddo


    Nnn=Nn0+Ng0
    allocate(point(1:Nnn,1:3))
    allocate(color(1:Nnn))
    color=0
    ! allocate(color0_face(1:Nn))

    

    nb_perm=0
    do i=1,Nn0
        point(i,1)=point0(i,1)
        point(i,2)=point0(i,2)
        point(i,3)=point0(i,3)
        ! if (color0(i)==111) then
        !     color(i)=111
            
        ! else if (color0(i)==1) then
        !     color(i)=1
        !     nb_perm=nb_perm+1
        ! else
        !     color(i)=0
        ! end if
        ! ! color(i)=color0(i)
        ! !color0_face(i)=color_face(i)
    enddo

    do i=1,Ng0
        point(i+Nn0,1)=pointe0(i,1)
        point(i+Nn0,2)=pointe0(i,2)
        point(i+Nn0,3)=pointe0(i,3)
        ! if (colore0(i)==111) then
        !     color(i+Nn0)=111
            
        ! else if (colore0(i)==1) then
        !     color(i+Nn0)=1
        !     nb_perm=nb_perm+1
        ! else
        !     color(i+Nn0)=0
        ! end if
        ! ! color(i+Nn0)=colore0(i)
        ! !color0_face(i+Nn)=colore_face(i)
    enddo

    allocate(pointex(1:Nee,1:6))
    allocate(pointey(1:Nee,1:6))
    allocate(pointez(1:Nee,1:6))

    pointex(:,1)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
    pointey(:,1)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
    pointez(:,1)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
    pointex(:,2)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
    pointey(:,2)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
    pointez(:,2)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
    pointex(:,3)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
    pointey(:,3)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
    pointez(:,3)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
    pointex(:,4)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
    pointey(:,4)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
    pointez(:,4)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
    pointex(:,5)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
    pointey(:,5)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
    pointez(:,5)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
    pointex(:,6)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
    pointey(:,6)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
    pointez(:,6)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))

    ii=0
    do i=1,Nee
      do l=1,6
          do k=1,Ng0
              if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-5).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-5)&
                                      .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-5)) then
                  ele(i,l+4)=k+Nn0
                  ii=ii+1
              endif
          enddo
      enddo
    enddo

    if (ii/=Nee*6) then
      print *,'fail to build p2 elements'
      stop
    end if

    deallocate(pointex)
    deallocate(pointey)
    deallocate(pointez)




  else if (dgr_fem=='p3') then

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!! p3 !!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    ! allocate(pointe(1:(Ng*2+Nf),1:3))
    allocate(pointe0(1:(Ng0*2+Nf0),1:3))
    allocate(colore0(1:(Ng0*2+Nf0)))
    ! allocate(colore_face(1:Ng))

    colore0(:)=0

    do i=0,Ng0*2-1,2
        pointe0(i+1,1)=point0(edge0(i/2+1,1),1)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
        pointe0(i+1,2)=point0(edge0(i/2+1,1),2)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
        pointe0(i+1,3)=point0(edge0(i/2+1,1),3)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
        pointe0(i+2,1)=point0(edge0(i/2+1,1),1)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
        pointe0(i+2,2)=point0(edge0(i/2+1,1),2)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
        pointe0(i+2,3)=point0(edge0(i/2+1,1),3)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))

      ! if ((color0(edge0(i/2+1,1))==111).and.(color0(edge0(i/2+1,2))==111)) then

      !     if ((abs(pointe0(i+1,1)-x_min)<1.0d-5).or.(abs(pointe0(i+1,1)-x_max)<1.0d-5).or.(abs(pointe0(i+1,2)-y_min)<1.0d-5).or.&
      !         (abs(pointe0(i+1,2)-y_max)<1.0d-5).or.(abs(pointe0(i+1,3)-z_min)<1.0d-5).or.(abs(pointe0(i+1,3)-z_max)<1.0d-5)) then
      !             colore0(i+1)=111

      !     end if
      !     if ((abs(pointe0(i+2,1)-x_min)<1.0d-5).or.(abs(pointe0(i+2,1)-x_max)<1.0d-5).or.(abs(pointe0(i+2,2)-y_min)<1.0d-5).or.&
      !         (abs(pointe0(i+2,2)-y_max)<1.0d-5).or.(abs(pointe0(i+2,3)-z_min)<1.0d-5).or.(abs(pointe0(i+2,3)-z_max)<1.0d-5)) then
      !             colore0(i+2)=111

      !     end if

      ! else if ((color0(edge0(i/2+1,1))==1).and.(color0(edge0(i/2+1,2))==1)) then

      !     ! if ((abs(pointe0(i+1,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+1,1)-1.227498d0)<1.0d-5)) then

      !         colore0(i+1)=1

      !     ! else if ((abs(pointe0(i+2,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+2,1)-1.227498d0)<1.0d-5)) then
            
      !         colore0(i+2)=1

      !     ! end if

      ! end if
    enddo

    do i=1,Nf0
        pointe0(2*Ng0+i,1)=1.0d0/3.0d0*(point0(face0(i,1),1)+point0(face0(i,2),1)+point0(face0(i,3),1))
        pointe0(2*Ng0+i,2)=1.0d0/3.0d0*(point0(face0(i,1),2)+point0(face0(i,2),2)+point0(face0(i,3),2))
        pointe0(2*Ng0+i,3)=1.0d0/3.0d0*(point0(face0(i,1),3)+point0(face0(i,2),3)+point0(face0(i,3),3))

        ! if ((color0(face0(i,1))==111).and.(color0(face0(i,2))==111).and.(color0(face0(i,3))==111)) then
        !     if ((abs(pointe0(2*Ng0+i,1)-x_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-x_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,2)-y_min)<1.0d-5).or.&
        !         (abs(pointe0(2*Ng0+i,2)-y_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_max)<1.0d-5)) then

        !         colore0(i+Ng0*2)=111


        !     end if
        ! else if ((color0(face0(i,1))==1).and.(color0(face0(i,2))==1).and.(color0(face0(i,3))==1)) then

        !     ! if ((abs(pointe0(2*Ng0+i,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-1.227498d0)<1.0d-5)) then

        !         colore0(i+Ng0*2)=1

        !     ! end if
        ! end if

    enddo

    Nnn=Nn0+Ng0*2+Nf0
    allocate(point(1:Nnn,1:3))
    allocate(color(1:Nnn))
    color=0
    ! allocate(color0_face(1:Nn))

    ! nb_perm=0
    do i=1,Nn0
        point(i,1)=point0(i,1)
        point(i,2)=point0(i,2)
        point(i,3)=point0(i,3)
        ! if (color0(i)==111) then
        !     color(i)=111
        ! else if (color0(i)==1) then
        !     color(i)=1
        !     nb_perm=nb_perm+1
        ! else
        !     color(i)=0
        ! end if
        ! ! color(i)=color0(i)
        ! !color0_face(i)=color_face(i)
    enddo
    do i=1,Ng0*2+Nf0
        point(i+Nn0,1)=pointe0(i,1)
        point(i+Nn0,2)=pointe0(i,2)
        point(i+Nn0,3)=pointe0(i,3)
        ! if (colore0(i)==111) then
        !     color(i+Nn0)=111
        ! else if (colore0(i)==1) then
        !     color(i+Nn0)=1
        !     nb_perm=nb_perm+1
        ! else
        !     color(i+Nn0)=0
        ! end if
        ! ! color(i+Nn0)=colore0(i)
        ! !color0_face(i+Nn)=colore_face(i)
    enddo


    allocate(pointex(1:Nee,1:12))
    allocate(pointey(1:Nee,1:12))
    allocate(pointez(1:Nee,1:12))

    pointex(:,1)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
    pointey(:,1)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
    pointez(:,1)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
    pointex(:,2)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
    pointey(:,2)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
    pointez(:,2)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
    pointex(:,3)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
    pointey(:,3)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
    pointez(:,3)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
    pointex(:,4)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
    pointey(:,4)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
    pointez(:,4)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
    pointex(:,5)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
    pointey(:,5)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
    pointez(:,5)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
    pointex(:,6)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
    pointey(:,6)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
    pointez(:,6)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
    pointex(:,7)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
    pointey(:,7)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
    pointez(:,7)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
    pointex(:,8)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
    pointey(:,8)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
    pointez(:,8)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
    pointex(:,9)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
    pointey(:,9)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
    pointez(:,9)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))

    pointex(:,10)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
    pointey(:,10)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
    pointez(:,10)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
    pointex(:,11)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
    pointey(:,11)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
    pointez(:,11)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
    pointex(:,12)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
    pointey(:,12)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
    pointez(:,12)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))



    ii=0
    do i=1,Nee
        do l=1,12
            do k=1,2*Ng0
                if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
                                        .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
                    ele(i,l+4)=k+Nn0
                    ii=ii+1
                endif
            enddo
        enddo
    enddo

    if (ii/=Nee*12) then
      print *,'fail to build p2 elements at edge points'
      stop
    end if





    allocate(pointfx(1:Nee,1:4))
    allocate(pointfy(1:Nee,1:4))
    allocate(pointfz(1:Nee,1:4))


    pointfx(:,1)=1.0d0/3.0d0*(point0(ele(:,2),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
    pointfy(:,1)=1.0d0/3.0d0*(point0(ele(:,2),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
    pointfz(:,1)=1.0d0/3.0d0*(point0(ele(:,2),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
    pointfx(:,2)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
    pointfy(:,2)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
    pointfz(:,2)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
    pointfx(:,3)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,4),1))
    pointfy(:,3)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,4),2))
    pointfz(:,3)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,4),3))
    pointfx(:,4)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,3),1))
    pointfy(:,4)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,3),2))
    pointfz(:,4)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,3),3))


    ! allocate(node(1:Ne,1:4))

    ii=0
    do i=1,Nee
        do l=1,4
            do k=1,Nf0
                if ((abs(pointfx(i,l)-point(k+Nn0+Ng0*2,1))<1.0d-6).and.(abs(pointfy(i,l)-point(k+Nn0+Ng0*2,2))<1.0d-6)&
                                        .and.(abs(pointfz(i,l)-point(k+Nn0+Ng0*2,3))<1.0d-6)) then
                    ele(i,l+16)=k+Nn0+Ng0*2
                    ii=ii+1
                endif
            enddo
        enddo
    enddo

    if (ii/=Nee*4) then
      print *,'fail to build p3 elements at face points'
      stop
    end if

    deallocate(pointex)
    deallocate(pointey)
    deallocate(pointez)
    deallocate(pointfx)
    deallocate(pointfy)
    deallocate(pointfz)


    
    end if !!! end p2/p3 selection


    ! deallocate(edge0)
    ! deallocate(point0)
    ! deallocate(color0)
    ! deallocate(face0)
    ! deallocate(pointe0)
    ! deallocate(colore0)
    

    ! deallocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
    ! deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
    ! deallocate(nb_perm)


end subroutine set_higher_degree_polynomials




subroutine set_periodic_boundary_mesh(Nn,Nnn,Ne,Nlocal,p,e,e_prime,e_prime2,color,color2,Nbc,BC,Nbc2,BC2,Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee,cell,shift)
  integer,intent(in) :: Nn,Nnn,Ne,Nlocal
  integer,intent(inout) :: Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee
  double precision,dimension(:,:),intent(inout) :: p
  integer,dimension(:,:),intent(inout) :: e
  integer,dimension(:,:),allocatable,intent(inout) :: e_prime,e_prime2
  integer,dimension(:),intent(inout) :: color
  integer,dimension(:),allocatable,intent(inout) :: color2
  integer,intent(inout) :: Nbc,Nbc2
  integer,dimension(:),allocatable,intent(inout) :: BC,BC2
  double precision,dimension(:,:),intent(inout) :: cell
  double precision,dimension(:),intent(inout) :: shift


  integer,allocatable :: i,j,k,l,ii
  double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
  integer,dimension(:),allocatable :: face1,face2,face3,face4,face5,face6,face1_temp,face2_temp,face3_temp,face4_temp,face5_temp,face6_temp
  integer,dimension(:),allocatable :: edge1,edge2,edge3,edge4,edge5,edge6,edge7,edge8,edge9,edge10,edge11,edge12
  integer,dimension(:),allocatable :: edge1_temp,edge2_temp,edge3_temp,edge4_temp!,edge5_temp,edge6_temp,edge7_temp,edge8_temp,edge9_temp,edge10_temp,edge11_temp,edge12_temp

  integer,dimension(:),allocatable :: vertex1,vertex2,vertex3,vertex4,vertex5,vertex6,vertex7,vertex8

  integer,dimension(:),allocatable :: perm,temp_perm,invperm
  double precision,dimension(:,:),allocatable :: point_temp
  integer,dimension(:),allocatable :: color_temp

  double precision,dimension(3,3) :: R_mapping_reverse
  double precision,dimension(:,:),allocatable :: p_prime,p_shifted,pp

  allocate(i,j,k,l)
  allocate(p_prime(Nnn,3))
  allocate(p_shifted(Nnn,3))

  do i=1,Nnn
      p_shifted(i,:)=p(i,:)-shift(:)
  enddo

  ! !!!! R_mapping is [[0.5,0.5,0.0],[0.5,0.0,0.5],[0.0,0.5,0.5]]
  ! R_mapping_reverse(1,:)=(/1.0d0,1.0d0,-1.0d0/)
  ! R_mapping_reverse(2,:)=(/1.0d0,-1.0d0,1.0d0/)
  ! R_mapping_reverse(3,:)=(/-1.0d0,1.0d0,1.0d0/)
  ! call dgemm('N','N',Nnn,3,3,1.0d0,p,Nnn,R_mapping_reverse,3,0.0d0,p_prime,Nnn)

  R_mapping_reverse = inv(cell)
  call dgemm('N','T',Nnn,3,3,2.0d0,p_shifted,Nnn,R_mapping_reverse,3,0.0d0,p_prime,Nnn)

  ! double precision :: lc

  ! lc = 5.4687d0

  allocate(x_min,x_max,y_min,y_max,z_min,z_max)

  x_min = minval(p_prime(1:Nnn,1))
  x_max = maxval(p_prime(1:Nnn,1))
  y_min = minval(p_prime(1:Nnn,2))
  y_max = maxval(p_prime(1:Nnn,2))
  z_min = minval(p_prime(1:Nnn,3))
  z_max = maxval(p_prime(1:Nnn,3))

  

  ! print *,'toto'

  ! allocate(color(Nnn))
  do i=1,Nnn
    if ((abs(p_prime(i,1)-x_min)<1.0d-4).or.(abs(p_prime(i,1)-x_max)<1.0d-4).or.(abs(p_prime(i,2)-y_min)<1.0d-4).or.(abs(p_prime(i,2)-y_max)<1.0d-4)&
    .or.(abs(p_prime(i,3)-z_min)<1.0d-4).or.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
      color(i)=111
    end if
  enddo

  allocate(vertex1(0),vertex2(0),vertex3(0),vertex4(0),vertex5(0),vertex6(0),vertex7(0),vertex8(0))
  ! l=0
  ! do i=1,Nnn
  !   if ((abs(p(i,1)-x_min)<1.0d-4).and.(abs(p(i,2)-y_min)<1.0d-4).and.(abs(p(i,3)-z_min)<1.0d-4)) then
  !     vertex1=[vertex1,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1)-x_min)<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
  !     vertex2=[vertex2,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2)-y_min)<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
  !     vertex3=[vertex3,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3)-z_min)<1.0d-4)) then
  !     vertex4=[vertex4,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1)-x_max)<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
  !     vertex5=[vertex5,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2)-y_max)<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
  !     vertex6=[vertex6,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3)-z_max)<1.0d-4)) then
  !     vertex7=[vertex7,(/i/)]
  !     ! l=l+1
  !   else if ((abs(p(i,1)-x_max)<1.0d-4).and.(abs(p(i,2)-y_max)<1.0d-4).and.(abs(p(i,3)-z_max)<1.0d-4)) then
  !     vertex8=[vertex8,(/i/)]
  !     ! l=l+1
  !   end if
  ! enddo
  ! l=0
  do i=1,Nnn
    if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
      vertex1=[vertex1,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
      vertex2=[vertex2,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
      vertex3=[vertex3,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
      vertex4=[vertex4,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
      vertex5=[vertex5,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
      vertex6=[vertex6,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
      vertex7=[vertex7,(/i/)]
      ! l=l+1
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
      vertex8=[vertex8,(/i/)]
      ! l=l+1
    end if
  enddo

  ! print *,'toto'

  ! print *,l

  ! do i=1,size(vertex1)
  !   print *,p_prime(vertex1(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex2)
  !   print *,p_prime(vertex2(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex3)
  !   print *,p_prime(vertex3(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex4)
  !   print *,p_prime(vertex4(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex5)
  !   print *,p_prime(vertex5(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex6)
  !   print *,p_prime(vertex6(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex7)
  !   print *,p_prime(vertex7(i),:)
  ! enddo

  ! print *,'==='

  ! do i=1,size(vertex8)
  !   print *,p_prime(vertex8(i),:)
  ! enddo

  ! stop





  allocate(edge1(0),edge2(0),edge3(0),edge4(0),edge5(0),edge6(0),edge7(0),edge8(0),edge9(0),edge10(0),edge11(0),edge12(0))
  do i=1,Nnn
    if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
      edge1=[edge1,(/i/)]
    else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
      edge2=[edge2,(/i/)]
    else if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
      edge3=[edge3,(/i/)]
    else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
      edge4=[edge4,(/i/)]
    ! end if
  ! enddo

  ! do i=1,Nnn
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
      edge5=[edge5,(/i/)]
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
      edge6=[edge6,(/i/)]
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
      edge7=[edge7,(/i/)]
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
      edge8=[edge8,(/i/)]
    ! end if
  ! enddo

  ! do i=1,Nnn
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
      edge9=[edge9,(/i/)]
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
      edge10=[edge10,(/i/)]
    else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
      edge11=[edge11,(/i/)]
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
      edge12=[edge12,(/i/)]
    end if
  enddo

  ! print *,size(edge1),size(edge2),size(edge3),size(edge4),size(edge5),size(edge6),size(edge7),size(edge8),size(edge9),size(edge10),size(edge11),size(edge12)

  ! stop


  allocate(edge1_temp(size(edge1)),edge2_temp(size(edge2)),edge3_temp(size(edge3)),edge4_temp(size(edge4)))

  ! ii=0
  do i=1,size(edge1)
    do j=1,size(edge2)
      if ((abs(p_prime(edge1(i),1)-p_prime(edge2(j),1))<1.0d-4)) then
        ! edge1_temp(i)=edge1(i)
        edge2_temp(i)=edge2(j)
        ! ii=ii+1
      end if
    enddo
    do j=1,size(edge3)
      if ((abs(p_prime(edge1(i),1)-p_prime(edge3(j),1))<1.0d-4)) then
        ! edge1_temp(i)=edge1(i)
        edge3_temp(i)=edge3(j)
        ! ii=ii+1
      end if
    enddo
    do j=1,size(edge4)
      if ((abs(p_prime(edge1(i),1)-p_prime(edge4(j),1))<1.0d-4)) then
        ! edge1_temp(i)=edge1(i)
        edge4_temp(i)=edge4(j)
        ! ii=ii+1
      end if
    enddo
  enddo

  ! print *,ii

  ! stop

  do i=1,size(edge1)
    ! edge1(i)=edge1_temp(i)
    edge2(i)=edge2_temp(i)
    edge3(i)=edge3_temp(i)
    edge4(i)=edge4_temp(i)
  enddo

  deallocate(edge1_temp,edge2_temp,edge3_temp,edge4_temp)
  allocate(edge1_temp(size(edge5)),edge2_temp(size(edge6)),edge3_temp(size(edge7)),edge4_temp(size(edge8)))

  do i=1,size(edge5)
    do j=1,size(edge6)
      if ((abs(p_prime(edge5(i),2)-p_prime(edge6(j),2))<1.0d-4)) then
        ! edge1_temp(i)=edge5(i)
        edge2_temp(i)=edge6(j)
      end if
    enddo
    do j=1,size(edge7)
      if ((abs(p_prime(edge5(i),2)-p_prime(edge7(j),2))<1.0d-4)) then
        ! edge1_temp(i)=edge5(i)
        edge3_temp(i)=edge7(j)
      end if
    enddo
    do j=1,size(edge8)
      if ((abs(p_prime(edge5(i),2)-p_prime(edge8(j),2))<1.0d-4)) then
        ! edge1_temp(i)=edge5(i)
        edge4_temp(i)=edge8(j)
      end if
    enddo
  enddo

  do i=1,size(edge5)
    ! edge5(i)=edge1_temp(i)
    edge6(i)=edge2_temp(i)
    edge7(i)=edge3_temp(i)
    edge8(i)=edge4_temp(i)
  enddo

  deallocate(edge1_temp,edge2_temp,edge3_temp,edge4_temp)
  allocate(edge1_temp(size(edge9)),edge2_temp(size(edge10)),edge3_temp(size(edge11)),edge4_temp(size(edge12)))

  do i=1,size(edge9)
    do j=1,size(edge10)
      if ((abs(p_prime(edge9(i),3)-p_prime(edge10(j),3))<1.0d-4)) then
        ! edge1_temp(i)=edge9(i)
        edge2_temp(i)=edge10(j)
      end if
    enddo
    do j=1,size(edge11)
      if ((abs(p_prime(edge9(i),3)-p_prime(edge11(j),3))<1.0d-4)) then
        ! edge1_temp(i)=edge9(i)
        edge3_temp(i)=edge11(j)
      end if
    enddo
    do j=1,size(edge12)
      if ((abs(p_prime(edge9(i),3)-p_prime(edge12(j),3))<1.0d-4)) then
        ! edge1_temp(i)=edge9(i)
        edge4_temp(i)=edge12(j)
      end if
    enddo
  enddo

  do i=1,size(edge9)
    ! edge9(i)=edge1_temp(i)
    edge10(i)=edge2_temp(i)
    edge11(i)=edge3_temp(i)
    edge12(i)=edge4_temp(i)
  enddo

  ! print *,'toto'



  allocate(face1(0),face2(0),face3(0),face4(0),face5(0),face6(0))
  do i=1,Nnn
    if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
        face1=[face1,(/i/)]
    else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
        face2=[face2,(/i/)]
      else if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
        face3=[face3,(/i/)]
      else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
        face4=[face4,(/i/)]
      else if ((abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
        face5=[face5,(/i/)]
      else if ((abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
        face6=[face6,(/i/)]
    end if
  enddo

  ! print *,size(face1),size(face2),size(face3),size(face4),size(face5),size(face6)

  ! stop


  allocate(face1_temp(size(face1)),face2_temp(size(face2)))
  do i=1,size(face1)
    do j=1,size(face2)
      if ((abs(p_prime(face1(i),2)-p_prime(face2(j),2))<1.0d-4).and.(abs(p_prime(face1(i),3)-p_prime(face2(j),3))<1.0d-4)) then
        ! face1_temp(i)=face1(i)
        face2_temp(i)=face2(j)
      end if
    enddo
  enddo
  do i=1,size(face1)
    ! face1(i)=face1_temp(i)
    face2(i)=face2_temp(i)
  enddo

  deallocate(face1_temp,face2_temp)
  allocate(face1_temp(size(face3)),face2_temp(size(face4)))
  do i=1,size(face3)
    do j=1,size(face4)
      if ((abs(p_prime(face3(i),1)-p_prime(face4(j),1))<1.0d-4).and.(abs(p_prime(face3(i),3)-p_prime(face4(j),3))<1.0d-4)) then
        ! face1_temp(i)=face3(i)
        face2_temp(i)=face4(j)
      end if
    enddo
  enddo
  do i=1,size(face3)
    ! face3(i)=face1_temp(i)
    face4(i)=face2_temp(i)
  enddo

  deallocate(face1_temp,face2_temp)
  allocate(face1_temp(size(face5)),face2_temp(size(face6)))
  do i=1,size(face5)
    do j=1,size(face6)
      if ((abs(p_prime(face5(i),1)-p_prime(face6(j),1))<1.0d-4).and.(abs(p_prime(face5(i),2)-p_prime(face6(j),2))<1.0d-4)) then
        ! face1_temp(i)=face5(i)
        face2_temp(i)=face6(j)
      end if
    enddo
  enddo
  do i=1,size(face5)
    ! face5(i)=face1_temp(i)
    face6(i)=face2_temp(i)
  enddo





  Nnn_prime = Nnn-7-size(edge2)*3-size(edge6)*3-size(edge10)*3-size(face2)-size(face4)-size(face6)

  ! print *,'toto'

  ! print *,Nnn,Nnn_prime

  ! stop

  ! print *,size(edge1),size(edge2),size(edge3),size(edge4)

  ! if ((size(edge1)/=size(edge2)).or.(size(edge1)/=size(edge3)).or.(size(edge1)/=size(edge4))) then
  !   print *,'** numbers of edge points are not the same. Please check the mesh.'
  !   stop
  ! end if

  ! allocate(edge1_temp(size(edge1)),edge2_temp(size(edge2)),edge3_temp(size(edge3)),edge4_temp(size(edge4)))

  ! do i=1,size(edge1)
  !   do j=1,size(edge2)
  !     if ((abs(p(edge1(i),3)-p(edge2(j),3))<1.0d-5)) then
  !       edge1_temp(i)=edge1(i)
  !       edge2_temp(i)=edge2(j)
  !     end if
  !   enddo
  !   do j=1,size(edge3)
  !     if ((abs(p(edge1(i),3)-p(edge3(j),3))<1.0d-5)) then
  !       edge1_temp(i)=edge1(i)
  !       edge3_temp(i)=edge3(j)
  !     end if
  !   enddo
  !   do j=1,size(edge4)
  !     if ((abs(p(edge1(i),3)-p(edge4(j),3))<1.0d-5)) then
  !       edge1_temp(i)=edge1(i)
  !       edge4_temp(i)=edge4(j)
  !     end if
  !   enddo
  ! enddo

  ! do i=1,size(edge1)
  !   edge1(i)=edge1_temp(i)
  !   edge2(i)=edge2_temp(i)
  !   edge3(i)=edge3_temp(i)
  !   edge4(i)=edge4_temp(i)
  ! enddo

  ! do i=1,size(edge1)
  !   print *,p(edge1(i),3),p(edge2(i),3),p(edge3(i),3),p(edge4(i),3)
  ! enddo

  ! allocate(face1(0),face2(0),face3(0),face4(0))
  ! do i=1,Nnn
  !   if ((abs((p(i,1)-x_min)/(p(edge4(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_min-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
  !       face1=[face1,(/i/)]
  !   else if ((abs((p(i,1)-x_min)/(p(edge2(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_max-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
  !       face2=[face2,(/i/)]
  !   else if ((abs((p(i,1)-p(edge2(1),1))/(x_max-p(edge2(1),1))-(p(i,2)-y_max)/(p(edge3(1),2)-y_max))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
  !       face3=[face3,(/i/)]
  !   else if ((abs((p(i,1)-p(edge4(1),1))/(x_max-p(edge4(1),1))-(p(i,2)-y_min)/(p(edge3(1),2)-y_min))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
  !       face4=[face4,(/i/)]
  !   end if
  ! enddo

  ! ! print *,size(face1),size(face2),size(face3),size(face4)


  ! allocate(face1_temp(size(face1)),face2_temp(size(face1)),face3_temp(size(face1)),face4_temp(size(face1)))

  ! do i=1,size(face1)
  !   do j=1,size(face3)
  !     if ((abs(p(face1(i),3)-p(face3(j),3))<1.0d-5).and.(abs((p(face3(j),1)-p(face1(i),1))-(x_max-x_min)/2.0d0)<1.0d-5)&
  !     .and.(abs((p(face3(j),2)-p(face1(i),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
  !       face1_temp(i)=face1(i)
  !       face3_temp(i)=face3(j)
  !     end if
  !   enddo
  ! enddo

  ! do i=1,size(face2)
  !   do j=1,size(face4)
  !     if ((abs(p(face2(i),3)-p(face4(j),3))<1.0d-5).and.(abs(p(face4(j),1)-p(face2(i),1)-(x_max-x_min)/2.0d0)<1.0d-5)&
  !     .and.(abs((p(face2(i),2)-p(face4(j),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
  !       face2_temp(i)=face2(i)
  !       face4_temp(i)=face4(j)
  !     end if
  !   enddo
  ! enddo


  ! do i=1,size(face1)
  !   face1(i)=face1_temp(i)
  !   face3(i)=face3_temp(i)
  ! enddo

  ! do i=1,size(face2)
  !   face2(i)=face2_temp(i)
  !   face4(i)=face4_temp(i)
  ! enddo

  ! ! do i=1,size(face1)
  ! !   print '(4F7.3)',p(face1(i),3),p(face2(i),3),p(face3(i),3),p(face4(i),3)
  ! ! enddo

  ! Nnn_prime = Nnn-size(edge2)-size(edge3)-size(edge4)-size(face3)-size(face4)

  ! print *,Nnn,Nnn_prime


  !!!! permute points

  allocate(perm(Nnn))
  perm=0
  perm(1)=vertex1(1)
  do i=1,size(edge1)
    perm(1+i)=edge1(i)
  enddo
  do i=1,size(edge5)
    perm(1+size(edge1)+i)=edge5(i)
  enddo
  do i=1,size(edge9)
    perm(1+size(edge1)+size(edge5)+i)=edge9(i)
  enddo

  do i=1,size(face1)
    perm(1+size(edge1)+size(edge5)+size(edge9)+i)=face1(i)
  enddo
  do i=1,size(face3)
    perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+i)=face3(i)
  enddo
  do i=1,size(face5)
    perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+i)=face5(i)
  enddo


  ! print *,'toto'

  


  perm(Nnn_prime+1)=vertex2(1)
  perm(Nnn_prime+2)=vertex3(1)
  perm(Nnn_prime+3)=vertex4(1)
  perm(Nnn_prime+4)=vertex5(1)
  perm(Nnn_prime+5)=vertex6(1)
  perm(Nnn_prime+6)=vertex7(1)
  perm(Nnn_prime+7)=vertex8(1)
  do i=1,size(edge2)
    perm(Nnn_prime+7+(i-1)*3+1)=edge2(i)
    perm(Nnn_prime+7+(i-1)*3+2)=edge3(i)
    perm(Nnn_prime+7+(i-1)*3+3)=edge4(i)
  enddo
  do i=1,size(edge6)
    perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+1)=edge6(i)
    perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+2)=edge7(i)
    perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+3)=edge8(i)
  enddo
  do i=1,size(edge10)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+1)=edge10(i)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+2)=edge11(i)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+3)=edge12(i)
  enddo

  do i=1,size(face2)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+i)=face2(i)
  enddo
  do i=1,size(face4)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+i)=face4(i)
  enddo
  do i=1,size(face6)
    perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+size(face4)+i)=face6(i)
  enddo


  ! print *,'toto'


  


  allocate(temp_perm(Nnn))
  temp_perm=0
  do i=1,1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+size(face5)
    temp_perm(perm(i))=1
  enddo


  ! print *,'toto'
  

  do i=1,7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+size(face4)+size(face6)
    ! print *,i,perm(Nnn_prime+i)
    temp_perm(perm(Nnn_prime+i))=1
  enddo

  ! stop

  ! print *,'toto'


  j=0
  do i=1,Nnn
    if (temp_perm(i)==0) then
      j=j+1
      perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+size(face5)+j)=i
    end if
  enddo
  ! do i=Nnn+1,Nn
  !   perm(i)=i
  ! enddo

  Nnn_vertex=1
  Nnn_edge=size(edge1)+size(edge5)+size(edge9)
  Nnn_face=size(face1)+size(face3)+size(face5)

  ! print *,'toto'

  ! stop


  ! ! allocate(i,j,k,l)
  ! ! allocate(face5(0),face6(0))

  ! ! do i=1,Nnn
  ! !   if (abs(p(i,1)-x_min)<1.0d-4) then
  ! !     face5=[face5,(/i/)]
  ! !   else if (abs(p(i,1)-x_max)<1.0d-4) then
  ! !     face6=[face6,(/i/)]
  ! !   end if
  ! ! enddo

  ! ! allocate(f5_temp(size(face5)),f6_temp(size(face5)))

  ! ! do i=1,size(face5)
  ! !   do j=1,size(face6)
  ! !     if ((abs(p(face5(i),2)-p(face6(j),2))<1.0d-5).and.(abs(p(face5(i),3)-p(face6(j),3))<1.0d-5)) then
  ! !       f5_temp(i)=face5(i)
  ! !       f6_temp(i)=face6(j)
  ! !     end if
  ! !   enddo
  ! ! enddo

  ! ! do i=1,size(face5)
  ! !   face5(i)=f5_temp(i)
  ! !   face6(i)=f6_temp(i)
  ! ! enddo

  ! ! Nnn_prime = Nnn-size(face5)



  ! !!!! permute points

  ! allocate(perm(Nn))
  ! perm=0
  ! do i=1,size(face5)
  !   perm(i)=face5(i)
  ! enddo

  ! do i=1,size(face6)
  !   perm(Nnn-size(face6)+i)=face6(i)
  ! enddo

  ! allocate(temp_perm(Nn))
  ! temp_perm=0
  ! do i=1,size(face5)
  !   if ((perm(i)>Nn).or.(perm(i)<1)) print *,i,perm(i)
  !   temp_perm(perm(i))=1
  ! enddo

  ! do i=1,size(face6)
  !   temp_perm(perm(Nnn-size(face6)+i))=1
  ! enddo

  ! j=0
  ! do i=1,Nnn
  !   if (temp_perm(i)==0) then
  !     j=j+1
  !     perm(size(face5)+j)=i
  !   end if
  ! enddo
  ! do i=Nnn+1,Nn
  !   perm(i)=i
  ! enddo





  p(:,:)=p(perm(:),:)   !!!! Amazing Fortran!!
  ! p_prime(:,:)=p_prime(perm(:),:)   !!!! Amazing Fortran!!
  color(:)=color(perm(:))

  ! print *,'toto'


  allocate(invperm(Nnn))
  invperm=0
  do i=1,Nnn
    invperm(perm(i))=i
  enddo

  ! print *,'toto'
  

  do i=1,Nee
    do j=1,Nlocal
      e(i,j)=invperm(e(i,j))
    enddo
  enddo

  ! print *,'toto'

  ! deallocate(BC)
  allocate(BC(0))
  Nbc=0
  do i=1,Nnn
    if (color(i)==111) then
      BC=[BC,(/i/)]
      Nbc=Nbc+1
    end if
  enddo

  ! print *,'toto'

  

  ! Nee=Ne

  
  ! !!!! permute elements

  ! deallocate(perm,temp_perm)
  ! allocate(perm(Ne))
  ! j=0
  ! do i=1,Ne
  !   ! if (color_element(i)==1) then
  !     j=j+1
  !     perm(j)=i
  !   ! end if
  ! enddo

  ! ! print *,j

  ! Nee=j

  

  ! allocate(temp_perm(Ne))
  ! temp_perm=0
  ! do i=1,Nee
  !   temp_perm(perm(i))=1
  ! enddo

  ! ! stop

  ! j=0
  ! do i=1,Ne
  !   if (temp_perm(i)==0) then
  !     j=j+1
  !     perm(Nee+j)=i
  !   end if
  ! enddo

  ! e(:,:)=e(perm(:),:)

  


  !!!! replace each boundary point with paired one N <- N'

  allocate(e_prime(Ne,Nlocal))
  e_prime=e

  ! ii=0
  do i=1,Nee
    do j=1,Nlocal
      if ((e(i,j)>Nnn_prime).and.(e(i,j)<Nnn_prime+7+1)) then
        e_prime(i,j)=1
      else if ((e(i,j)>Nnn_prime+7).and.(e(i,j)<Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+1)) then
        ! e_prime(i,j)=e(i,j)-Nnn_prime
        ! e_prime(i,j)=(e(i,j)-Nnn_prime-7)/3+1
        e_prime(i,j)=1+(e(i,j)-Nnn_prime-7-1)/3+1
        ! ii=ii+1
      else if ((e(i,j)>Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3).and.(e(i,j)<Nnn+1)) then
        ! e_prime(i,j)=e(i,j)-Nnn_prime-7-size(edge2)*3-size(edge6)*3-size(edge10)*3
        e_prime(i,j)=e(i,j)-Nnn_prime-6-size(edge2)*2-size(edge6)*2-size(edge10)*2
      end if
    enddo
  enddo

  ! print *,ii

  ! stop

  ! print *,'toto'

  ! !!!! replace each boundary point with paired one N' <- N

  ! allocate(e_prime2(Ne,Nlocal))
  ! e_prime2=e
  ! do i=1,Ne
  !   do j=1,Nlocal
  !     if (e(i,j)<=Nnn-Nnn_prime) then
  !       e_prime2(i,j)=e(i,j)+Nnn_prime
  !     end if
  !   enddo
  ! enddo



  !!!!!! mark BC nodes of the unitcell for solving Poisson equation later
  allocate(color2(Nnn))
  color2=0
  color2=color

  ! print *,'toto'

  ! do i=1,size(edge1)+size(face1)+size(face2)
  !     ! if ((abs(p(i,1)-x_min)<1.0d-5).or.(abs(p(i,1)-x_max)<1.0d-5).or.(abs(p(i,2)-y_min)<1.0d-5).or.&
  !     !     (abs(p(i,2)-y_max)<1.0d-5).or.(abs(p(i,3)-z_min)<1.0d-5).or.(abs(p(i,3)-z_max)<1.0d-5)) then
  !         color2(i)=111
  !     ! else if (color00(i)==1) then
  !     !     color0(i)=1
  !     ! end if
  ! enddo
  ! do i=Nnn_prime+1,Nnn
  !   color2(i)=111
  ! enddo


  allocate(BC2(0))
  Nbc2=0
  do i=1,Nnn
    if (color2(i)==111) then
      BC2=[BC2,(/i/)]
      Nbc2=Nbc2+1
    end if
  enddo

  ! print *,'toto'



  deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
  deallocate(i,j,k,l)
  ! deallocate(face5,face6,f5_temp,f6_temp)
  deallocate(perm,temp_perm,invperm)


end subroutine set_periodic_boundary_mesh




subroutine construct_NnToNg_pbc(Nee,Nquadrature,Nlocal)

  integer,intent(in) :: Nee,Nquadrature,Nlocal
  integer :: i,j,k,l,ii,neigh_size
  complex(kind=(kind(1.0d0))) :: x,y
  ! double precision, dimension(:), allocatable :: basis_function
  complex(kind=(kind(1.0d0))),dimension(:),allocatable :: xy_AB

  ! call gaussian_integral

  ! allocate(basis_function(10))

  y=cmplx(0.0d0,0.0d0,8)

  if (Nlocal==10) then

  do i=1,Nee
      do j=1,Nquadrature
          call basis_p2(gpoint(j,:))
          do k=1,Nlocal
              x=cmplx(phi_p2(k),0.0d0,8)
              call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insert(ele_pbc(i,k))
              call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insertAB(ele_pbc(i,k),x,y)
          enddo
      enddo
  enddo

  neigh_size = 0
  do i=1,Nee*Nquadrature
      neigh_size=neigh_size+neigh_NnToNg_pbc(i)%size
  enddo


  allocate(xy_AB(1:2))

  allocate(NnToNg_pbc(neigh_size))
  allocate(NnToNg_IA_pbc(Nee*Nquadrature+1))
  allocate(NnToNg_JA_pbc(neigh_size))
  allocate(NnToNg_IA_pbc_pntrb(Nee*Nquadrature))
  allocate(NnToNg_IA_pbc_pntre(Nee*Nquadrature))

  ii=0
  do i=1,Nee*Nquadrature
      NnToNg_IA_pbc(i)=ii+1
      do l=1,neigh_NnToNg_pbc(i)%size
          ii=ii+1
          NnToNg_JA_pbc(ii)=neigh_NnToNg_pbc(i)%get(l)
          xy_AB=neigh_NnToNg_pbc(i)%getab(l)
          NnToNg_pbc(ii)=dble(xy_AB(1))
      enddo
  enddo

  NnToNg_IA_pbc(Nee*Nquadrature+1)=neigh_size+1

  NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Nee*Nquadrature)
  NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Nee*Nquadrature+1)


else if (Nlocal==20) then

  do i=1,Nee
      do j=1,Nquadrature
          call basis_p3(gpoint(j,:))
          do k=1,Nlocal
              x=cmplx(phi_p3(k),0.0d0,8)
              call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insert(ele_pbc(i,k))
              call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insertAB(ele_pbc(i,k),x,y)
          enddo
      enddo
  enddo


  neigh_size = 0
  do i=1,Nee*Nquadrature
      neigh_size=neigh_size+neigh_NnToNg_pbc(i)%size
  enddo


  allocate(xy_AB(1:2))

  allocate(NnToNg_pbc(neigh_size))
  allocate(NnToNg_IA_pbc(Nee*Nquadrature+1))
  allocate(NnToNg_JA_pbc(neigh_size))
  allocate(NnToNg_IA_pbc_pntrb(Nee*Nquadrature))
  allocate(NnToNg_IA_pbc_pntre(Nee*Nquadrature))

  ii=0
  do i=1,Nee*Nquadrature
      NnToNg_IA_pbc(i)=ii+1
      do l=1,neigh_NnToNg_pbc(i)%size
          ii=ii+1
          NnToNg_JA_pbc(ii)=neigh_NnToNg_pbc(i)%get(l)
          xy_AB=neigh_NnToNg_pbc(i)%getab(l)
          NnToNg_pbc(ii)=dble(xy_AB(1))
      enddo
  enddo

  NnToNg_IA_pbc(Nee*Nquadrature+1)=neigh_size+1

  NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Nee*Nquadrature)
  NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Nee*Nquadrature+1)


!   do i=1,Ne
!     do j=1,Nquadrature
!         call basis_p3(gpoint(j,:))
!         do k=1,Nlocal
!             x=cmplx(phi_p3(k),0.0d0,8)
!             call neigh_NnToNg((i-1)*Nquadrature+j)%insert(ele(i,k))
!             call neigh_NnToNg((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!         enddo
!     enddo
! enddo


! neigh_size = 0
! do i=1,Ne*Nquadrature
!     neigh_size=neigh_size+neigh_NnToNg(i)%size
! enddo


! allocate(xy_AB(1:2))

! allocate(NnToNg(neigh_size))
! allocate(NnToNg_IA(Ne*Nquadrature+1))
! allocate(NnToNg_JA(neigh_size))
! allocate(NnToNg_IA_pntrb(Ne*Nquadrature))
! allocate(NnToNg_IA_pntre(Ne*Nquadrature))

! ii=0
! do i=1,Ne*Nquadrature
!     NnToNg_IA(i)=ii+1
!     do l=1,neigh_NnToNg(i)%size
!         ii=ii+1
!         NnToNg_JA(ii)=neigh_NnToNg(i)%get(l)
!         xy_AB=neigh_NnToNg(i)%getab(l)
!         NnToNg(ii)=real(xy_AB(1))
!     enddo
! enddo

! NnToNg_IA(Ne*Nquadrature+1)=neigh_size+1

! NnToNg_IA_pntrb=NnToNg_IA(1:Ne*Nquadrature)
! NnToNg_IA_pntre=NnToNg_IA(2:Ne*Nquadrature+1)

end if !!!! end p2/p3 selection


  deallocate(xy_AB)
  ! deallocate(basis_function)



end subroutine construct_NnToNg_pbc



subroutine zsave_system_mtx(name,sym,SA,ISA,JSA,SB)
  !!! save matA in coordinate format
      character(len=*),intent(in) :: name
      character(len=1),intent(in) :: sym
      complex(kind=(kind(1.0d0))),dimension(:),intent(in) :: SA,SB
      integer,dimension(:),intent(in) :: ISA,JSA
      
      integer :: i,k
  
     
      open(10,file=trim(adjustl(name))//"A.mtx",status='replace')
      if (sym/='Y') then
         write(10,'(A)') "%%MatrixMarket matrix coordinate real general"
      else
         write(10,'(A)') "%%MatrixMarket matrix coordinate real symmetric"
      end if
      
      write(10,*) size(ISA)-1,size(ISA)-1,size(JSA)
      do i=1,size(ISA)-1
         do k=isa(i),isa(i+1)-1
            write(10,*) i,jsa(k),dble(sa(k)),aimag(sa(k))
         enddo
      end do
      close(10)
      
      open(10,file=trim(adjustl(name))//"B.mtx",status='replace')
        if (sym/='Y') then
         write(10,'(A)') "%%MatrixMarket matrix coordinate real general"
      else
         write(10,'(A)') "%%MatrixMarket matrix coordinate real symmetric"
      end if
      write(10,*) size(ISA)-1,size(ISA)-1,size(JSA)
      do i=1,size(ISA)-1
        do k=isa(i),isa(i+1)-1
           write(10,*) i,jsa(k),dble(sb(k)),aimag(sb(k))
        enddo
     end do
      close(10)
  
  !! compress
  !    call execute_command_line('gzip '//trim(adjustl(name))//"A.mtx")
  !    call execute_command_line('gzip '//trim(adjustl(name))//"B.mtx")
  
      
  
    end subroutine zsave_system_mtx




! function interpo_gaussian(e1,e2,e3,e4,g,f1,f2,f3,f4) result(f)

!     integer,intent(in) :: e1,e2,e3,e4
!     double precision,intent(in) :: f1,f2,f3,f4
!     double precision,dimension(1:3),intent(in) :: g
!     double precision :: V,V1,V2,V3,V4,f
  
  
!     call jacobian(e1,e2,e3,e4)
!     V=Jdet
!     call jacobian1(g(1),g(2),g(3),point(e2,1),point(e2,2),point(e2,3)&
!                   ,point(e3,1),point(e3,2),point(e3,3),point(e4,1),point(e4,2),point(e4,3))
!     V1=Jdet1
!     call jacobian1(point(e1,1),point(e1,2),point(e1,3),g(1),g(2),g(3)&
!                   ,point(e3,1),point(e3,2),point(e3,3),point(e4,1),point(e4,2),point(e4,3))
!     V2=Jdet1
!     call jacobian1(point(e1,1),point(e1,2),point(e1,3),point(e2,1),point(e2,2),point(e2,3)&
!                   ,g(1),g(2),g(3),point(e4,1),point(e4,2),point(e4,3))
!     V3=Jdet1
!     call jacobian1(point(e1,1),point(e1,2),point(e1,3),point(e2,1),point(e2,2),point(e2,3)&
!                   ,point(e3,1),point(e3,2),point(e3,3),g(1),g(2),g(3))
!     V4=Jdet1
  
  
!     f=f1*V1/V+f2*V2/V+f3*V3/V+f4*V4/V
  
  
!   end function interpo_gaussian


!   subroutine psi_interpolation0(Ne,Nquadrature,states,degree)
!     integer,intent(in) :: Ne,Nquadrature,states,degree
!     integer :: i,ii,jj,kk
!     double precision,dimension(:),allocatable :: location!,basis_function
!     double precision,dimension(:,:),allocatable :: f
!     double precision :: f0


!     if (degree==2) then

!     allocate(location(1:3))
!     allocate(f(1:10,1:states))
!     ! allocate(basis_function(1:10))

!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         psi_g(i,ii)%location=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psi(ele(i,1 ),1:states)
!         f(2 ,:)=psi(ele(i,2 ),1:states)
!         f(3 ,:)=psi(ele(i,3 ),1:states)
!         f(4 ,:)=psi(ele(i,4 ),1:states)
!         f(5 ,:)=psi(ele(i,5 ),1:states)
!         f(6 ,:)=psi(ele(i,6 ),1:states)
!         f(7 ,:)=psi(ele(i,7 ),1:states)
!         f(8 ,:)=psi(ele(i,8 ),1:states)
!         f(9 ,:)=psi(ele(i,9 ),1:states)
!         f(10,:)=psi(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           psi_g(i,ii)%state_value(jj)=f0
!         enddo
      
!       enddo
!     enddo

!     deallocate(location)
!     deallocate(f)
!     ! deallocate(basis_function)


!     else if (degree==3) then

!       allocate(location(1:3))
!       allocate(f(1:20,1:states))
!       ! allocate(basis_function(1:10))
  
!       do i=1,Ne
!         call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!         ! call gaussian_integral
  
!         do ii=1,Nquadrature
!           location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
  
!           psi_g(i,ii)%location=location
  
!           call basis_p3(gpoint(ii,:))
  
!           f(1 ,:)=psi(ele(i,1 ),1:states)
!           f(2 ,:)=psi(ele(i,2 ),1:states)
!           f(3 ,:)=psi(ele(i,3 ),1:states)
!           f(4 ,:)=psi(ele(i,4 ),1:states)
!           f(5 ,:)=psi(ele(i,5 ),1:states)
!           f(6 ,:)=psi(ele(i,6 ),1:states)
!           f(7 ,:)=psi(ele(i,7 ),1:states)
!           f(8 ,:)=psi(ele(i,8 ),1:states)
!           f(9 ,:)=psi(ele(i,9 ),1:states)
!           f(10,:)=psi(ele(i,10),1:states)
!           f(11,:)=psi(ele(i,11),1:states)
!           f(12,:)=psi(ele(i,12),1:states)
!           f(13,:)=psi(ele(i,13),1:states)
!           f(14,:)=psi(ele(i,14),1:states)
!           f(15,:)=psi(ele(i,15),1:states)
!           f(16,:)=psi(ele(i,16),1:states)
!           f(17,:)=psi(ele(i,17),1:states)
!           f(18,:)=psi(ele(i,18),1:states)
!           f(19,:)=psi(ele(i,19),1:states)
!           f(20,:)=psi(ele(i,20),1:states)
  
          
!           do jj=1,states
!             f0=0.0d0
!             do kk=1,20
!               f0=f0+f(kk,jj)*phi_p3(kk)
!             enddo
!             psi_g(i,ii)%state_value(jj)=f0
!           enddo
        
!         enddo
!       enddo
  
!       deallocate(location)
!       deallocate(f)
!       ! deallocate(basis_function)

!     end if

!   end subroutine psi_interpolation0

!   subroutine psi_interpolation(Ne,Nquadrature,states,type,degree)
!     integer,intent(in) :: Ne,Nquadrature,states,type,degree
!     integer :: i,ii,jj,kk
!     double precision,dimension(:),allocatable :: location!,basis_function
!     double precision,dimension(:,:),allocatable :: f
!     double precision :: f0


!     if (degree==2) then

!     allocate(location(1:3))
!     allocate(f(1:10,1:states))
!     ! allocate(basis_function(1:10))


!     if (type==0) then

!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         psi_g(i,ii)%location=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psi(ele(i,1 ),1:states)
!         f(2 ,:)=psi(ele(i,2 ),1:states)
!         f(3 ,:)=psi(ele(i,3 ),1:states)
!         f(4 ,:)=psi(ele(i,4 ),1:states)
!         f(5 ,:)=psi(ele(i,5 ),1:states)
!         f(6 ,:)=psi(ele(i,6 ),1:states)
!         f(7 ,:)=psi(ele(i,7 ),1:states)
!         f(8 ,:)=psi(ele(i,8 ),1:states)
!         f(9 ,:)=psi(ele(i,9 ),1:states)
!         f(10,:)=psi(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           psi_g(i,ii)%state_value(jj)=f0
!         enddo
      
!       enddo
!     enddo
  
!   else if (type==1) then
!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         point_g((i-1)*Nquadrature+ii,:)=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psi(ele(i,1 ),1:states)
!         f(2 ,:)=psi(ele(i,2 ),1:states)
!         f(3 ,:)=psi(ele(i,3 ),1:states)
!         f(4 ,:)=psi(ele(i,4 ),1:states)
!         f(5 ,:)=psi(ele(i,5 ),1:states)
!         f(6 ,:)=psi(ele(i,6 ),1:states)
!         f(7 ,:)=psi(ele(i,7 ),1:states)
!         f(8 ,:)=psi(ele(i,8 ),1:states)
!         f(9 ,:)=psi(ele(i,9 ),1:states)
!         f(10,:)=psi(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           psi_point_g((i-1)*Nquadrature+ii,jj)=f0
!         enddo
      
!       enddo
!     enddo

!   end if

!   deallocate(location)
!   deallocate(f)
!   ! deallocate(basis_function)

! else if (degree==3) then


!   allocate(location(1:3))
!     allocate(f(1:20,1:states))
!     ! allocate(basis_function(1:10))


!     if (type==0) then

!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         psi_g(i,ii)%location=location

!         call basis_p3(gpoint(ii,:))

!         f(1 ,:)=psi(ele(i,1 ),1:states)
!         f(2 ,:)=psi(ele(i,2 ),1:states)
!         f(3 ,:)=psi(ele(i,3 ),1:states)
!         f(4 ,:)=psi(ele(i,4 ),1:states)
!         f(5 ,:)=psi(ele(i,5 ),1:states)
!         f(6 ,:)=psi(ele(i,6 ),1:states)
!         f(7 ,:)=psi(ele(i,7 ),1:states)
!         f(8 ,:)=psi(ele(i,8 ),1:states)
!         f(9 ,:)=psi(ele(i,9 ),1:states)
!         f(10,:)=psi(ele(i,10),1:states)
!         f(11,:)=psi(ele(i,11),1:states)
!         f(12,:)=psi(ele(i,12),1:states)
!         f(13,:)=psi(ele(i,13),1:states)
!         f(14,:)=psi(ele(i,14),1:states)
!         f(15,:)=psi(ele(i,15),1:states)
!         f(16,:)=psi(ele(i,16),1:states)
!         f(17,:)=psi(ele(i,17),1:states)
!         f(18,:)=psi(ele(i,18),1:states)
!         f(19,:)=psi(ele(i,19),1:states)
!         f(20,:)=psi(ele(i,20),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,20
!             f0=f0+f(kk,jj)*phi_p3(kk)
!           enddo
!           psi_g(i,ii)%state_value(jj)=f0
!         enddo
      
!       enddo
!     enddo
  
!   else if (type==1) then
!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         point_g((i-1)*Nquadrature+ii,:)=location

!         call basis_p3(gpoint(ii,:))

!         f(1 ,:)=psi(ele(i,1 ),1:states)
!         f(2 ,:)=psi(ele(i,2 ),1:states)
!         f(3 ,:)=psi(ele(i,3 ),1:states)
!         f(4 ,:)=psi(ele(i,4 ),1:states)
!         f(5 ,:)=psi(ele(i,5 ),1:states)
!         f(6 ,:)=psi(ele(i,6 ),1:states)
!         f(7 ,:)=psi(ele(i,7 ),1:states)
!         f(8 ,:)=psi(ele(i,8 ),1:states)
!         f(9 ,:)=psi(ele(i,9 ),1:states)
!         f(10,:)=psi(ele(i,10),1:states)
!         f(11,:)=psi(ele(i,11),1:states)
!         f(12,:)=psi(ele(i,12),1:states)
!         f(13,:)=psi(ele(i,13),1:states)
!         f(14,:)=psi(ele(i,14),1:states)
!         f(15,:)=psi(ele(i,15),1:states)
!         f(16,:)=psi(ele(i,16),1:states)
!         f(17,:)=psi(ele(i,17),1:states)
!         f(18,:)=psi(ele(i,18),1:states)
!         f(19,:)=psi(ele(i,19),1:states)
!         f(20,:)=psi(ele(i,20),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,20
!             f0=f0+f(kk,jj)*phi_p3(kk)
!           enddo
!           psi_point_g((i-1)*Nquadrature+ii,jj)=f0
!         enddo
      
!       enddo
!     enddo

!   end if

!   deallocate(location)
!   deallocate(f)
!   ! deallocate(basis_function)

! end if


!   end subroutine psi_interpolation

!   subroutine psi_interpolation_HF(Ne,Nquadrature,states,type)
!     integer,intent(in) :: Ne,Nquadrature,states,type
!     integer :: i,ii,jj,kk
!     double precision,dimension(:),allocatable :: location,basis_function
!     double precision,dimension(:,:),allocatable :: f
!     double precision :: f0


!     allocate(location(1:3))
!     allocate(f(1:10,1:states))
!     allocate(basis_function(1:10))


!     if (type==0) then

!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         psi_g(i,ii)%location=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psi_i(ele(i,1 ),1:states)
!         f(2 ,:)=psi_i(ele(i,2 ),1:states)
!         f(3 ,:)=psi_i(ele(i,3 ),1:states)
!         f(4 ,:)=psi_i(ele(i,4 ),1:states)
!         f(5 ,:)=psi_i(ele(i,5 ),1:states)
!         f(6 ,:)=psi_i(ele(i,6 ),1:states)
!         f(7 ,:)=psi_i(ele(i,7 ),1:states)
!         f(8 ,:)=psi_i(ele(i,8 ),1:states)
!         f(9 ,:)=psi_i(ele(i,9 ),1:states)
!         f(10,:)=psi_i(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           psi_g(i,ii)%state_value(jj)=f0
!         enddo
      
!       enddo
!     enddo
  
!   else if (type==1) then
!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         point_g((i-1)*Nquadrature+ii,:)=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psii(ele(i,1 ),1:states)
!         f(2 ,:)=psii(ele(i,2 ),1:states)
!         f(3 ,:)=psii(ele(i,3 ),1:states)
!         f(4 ,:)=psii(ele(i,4 ),1:states)
!         f(5 ,:)=psii(ele(i,5 ),1:states)
!         f(6 ,:)=psii(ele(i,6 ),1:states)
!         f(7 ,:)=psii(ele(i,7 ),1:states)
!         f(8 ,:)=psii(ele(i,8 ),1:states)
!         f(9 ,:)=psii(ele(i,9 ),1:states)
!         f(10,:)=psii(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           psi_point_g((i-1)*Nquadrature+ii,jj)=f0
!         enddo
      
!       enddo
!     enddo

!   end if



!   end subroutine psi_interpolation_HF

!   ! subroutine psi_gradient_interpolation(Ne,Nquadrature,states,type)
!   !   integer,intent(in) :: Ne,Nquadrature,states,type
!   !   integer :: i,ii,jj,kk
!   !   double precision,dimension(:),allocatable :: location,basis_function
!   !   double precision,dimension(:,:),allocatable :: f
!   !   double precision :: f0


!   !   allocate(location(1:3))
!   !   allocate(f(1:10,1:states))
!   !   allocate(basis_function(1:10))
  

!   !   do i=1,Ne
!   !     call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!   !     call gaussian_integral

!   !     do ii=1,Nquadrature
!   !       location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!   !       point_g((i-1)*Nquadrature+ii,:)=location

!   !       basis_function = basis_p2(gpoint(ii,:))

!   !       f(1 ,:)=psi(ele(i,1 ),1:states)
!   !       f(2 ,:)=psi(ele(i,2 ),1:states)
!   !       f(3 ,:)=psi(ele(i,3 ),1:states)
!   !       f(4 ,:)=psi(ele(i,4 ),1:states)
!   !       f(5 ,:)=psi(ele(i,5 ),1:states)
!   !       f(6 ,:)=psi(ele(i,6 ),1:states)
!   !       f(7 ,:)=psi(ele(i,7 ),1:states)
!   !       f(8 ,:)=psi(ele(i,8 ),1:states)
!   !       f(9 ,:)=psi(ele(i,9 ),1:states)
!   !       f(10,:)=psi(ele(i,10),1:states)

        
!   !       do jj=1,states
!   !         f0=0.0d0
!   !         do kk=1,10
!   !           f0=f0+f(kk,jj)*basis_function(kk)
!   !         enddo
!   !         psi_point_g((i-1)*Nquadrature+ii,jj)=f0
!   !       enddo
      
!   !     enddo
!   !   enddo





!   ! end subroutine psi_gradient_interpolation


!   subroutine psi_interpolation_GW(Ne,Nquadrature,states)
!     integer,intent(in) :: Ne,Nquadrature,states
!     integer :: i,ii,jj,kk
!     double precision,dimension(:),allocatable :: location!,basis_function
!     double precision,dimension(:,:),allocatable :: f
!     double precision :: f0


!     allocate(location(1:3))
!     allocate(f(1:10,1:states))
!     ! allocate(basis_function(1:10))

!     do i=1,Ne
!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
!       ! call gaussian_integral

!       do ii=1,Nquadrature
!         ! location = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!         ! psi_g(i,ii)%location=location

!         call basis_p2(gpoint(ii,:))

!         f(1 ,:)=psi_GW(ele(i,1 ),1:states)
!         f(2 ,:)=psi_GW(ele(i,2 ),1:states)
!         f(3 ,:)=psi_GW(ele(i,3 ),1:states)
!         f(4 ,:)=psi_GW(ele(i,4 ),1:states)
!         f(5 ,:)=psi_GW(ele(i,5 ),1:states)
!         f(6 ,:)=psi_GW(ele(i,6 ),1:states)
!         f(7 ,:)=psi_GW(ele(i,7 ),1:states)
!         f(8 ,:)=psi_GW(ele(i,8 ),1:states)
!         f(9 ,:)=psi_GW(ele(i,9 ),1:states)
!         f(10,:)=psi_GW(ele(i,10),1:states)

        
!         do jj=1,states
!           f0=0.0d0
!           do kk=1,10
!             f0=f0+f(kk,jj)*phi_p2(kk)
!           enddo
!           ! psi_g(i,ii)%state_value(jj)=f0
!           psi_GW_g((i-1)*Nquadrature+ii,jj)=f0
!         enddo
      
!       enddo
!     enddo

!     deallocate(location)
!     deallocate(f)
!     ! deallocate(basis_function)

!   end subroutine psi_interpolation_GW




!   subroutine construct_volumegweight(Ne,Nquadrature)

!     integer,intent(in) :: Ne,Nquadrature
!     integer :: i,j

!     volumegweight=0.0d0

!     ! call gaussian_integral

!     do i=1,Ne
!         do j=1,Nquadrature
!             volumegweight((i-1)*Nquadrature+j)=volume(i)*gweight(j)
!         enddo
!     enddo

! end subroutine construct_volumegweight



! subroutine construct_NnToNg(Ne,Nquadrature,Nlocal)

!     integer,intent(in) :: Ne,Nquadrature,Nlocal
!     integer :: i,j,k,l,ii,neigh_size
!     complex(kind=(kind(1.0d0))) :: x,y
!     ! double precision, dimension(:), allocatable :: basis_function
!     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: xy_AB

!     ! call gaussian_integral

!     ! allocate(basis_function(10))

!     y=cmplx(0.0d0,0.0d0,8)

!     if (Nlocal==10) then

!     do i=1,Ne
!         do j=1,Nquadrature
!             call basis_p2(gpoint(j,:))
!             do k=1,Nlocal
!                 x=cmplx(phi_p2(k),0.0d0,8)
!                 call neigh_NnToNg((i-1)*Nquadrature+j)%insert(ele(i,k))
!                 call neigh_NnToNg((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!             enddo
!         enddo
!     enddo


!     neigh_size = 0
!     do i=1,Ne*Nquadrature
!         neigh_size=neigh_size+neigh_NnToNg(i)%size
!     enddo


!     allocate(xy_AB(1:2))

!     allocate(NnToNg(neigh_size))
!     allocate(NnToNg_IA(Ne*Nquadrature+1))
!     allocate(NnToNg_JA(neigh_size))
!     allocate(NnToNg_IA_pntrb(Ne*Nquadrature))
!     allocate(NnToNg_IA_pntre(Ne*Nquadrature))

!     ii=0
!     do i=1,Ne*Nquadrature
!         NnToNg_IA(i)=ii+1
!         do l=1,neigh_NnToNg(i)%size
!             ii=ii+1
!             NnToNg_JA(ii)=neigh_NnToNg(i)%get(l)
!             xy_AB=neigh_NnToNg(i)%getab(l)
!             NnToNg(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     NnToNg_IA(Ne*Nquadrature+1)=neigh_size+1

!     NnToNg_IA_pntrb=NnToNg_IA(1:Ne*Nquadrature)
!     NnToNg_IA_pntre=NnToNg_IA(2:Ne*Nquadrature+1)


!   else if (Nlocal==20) then


!     do i=1,Ne
!       do j=1,Nquadrature
!           call basis_p3(gpoint(j,:))
!           do k=1,Nlocal
!               x=cmplx(phi_p3(k),0.0d0,8)
!               call neigh_NnToNg((i-1)*Nquadrature+j)%insert(ele(i,k))
!               call neigh_NnToNg((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!           enddo
!       enddo
!   enddo


!   neigh_size = 0
!   do i=1,Ne*Nquadrature
!       neigh_size=neigh_size+neigh_NnToNg(i)%size
!   enddo


!   allocate(xy_AB(1:2))

!   allocate(NnToNg(neigh_size))
!   allocate(NnToNg_IA(Ne*Nquadrature+1))
!   allocate(NnToNg_JA(neigh_size))
!   allocate(NnToNg_IA_pntrb(Ne*Nquadrature))
!   allocate(NnToNg_IA_pntre(Ne*Nquadrature))

!   ii=0
!   do i=1,Ne*Nquadrature
!       NnToNg_IA(i)=ii+1
!       do l=1,neigh_NnToNg(i)%size
!           ii=ii+1
!           NnToNg_JA(ii)=neigh_NnToNg(i)%get(l)
!           xy_AB=neigh_NnToNg(i)%getab(l)
!           NnToNg(ii)=dble(xy_AB(1))
!       enddo
!   enddo

!   NnToNg_IA(Ne*Nquadrature+1)=neigh_size+1

!   NnToNg_IA_pntrb=NnToNg_IA(1:Ne*Nquadrature)
!   NnToNg_IA_pntre=NnToNg_IA(2:Ne*Nquadrature+1)

! end if !!!! end p2/p3 selection


!     deallocate(xy_AB)
!     ! deallocate(basis_function)



! end subroutine construct_NnToNg

! subroutine gauss_points(Ne,Nquadrature)
!   integer,intent(in) :: Ne,Nquadrature

!   integer,allocatable :: i,ii

!   allocate(i,ii)

!   ! call gaussian_integral

!   do i=1,Ne

!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
      
!       do ii=1,Nquadrature

!           point_g((i-1)*Nquadrature+ii,:) = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!       enddo
!   enddo

!   deallocate(i,ii)

! end subroutine gauss_points


! subroutine gauss_points_pbc(Nee,Nquadrature)
!   integer,intent(in) :: Nee,Nquadrature

!   integer,allocatable :: i,ii

!   allocate(i,ii)

!   ! call gaussian_integral

!   do i=1,Nee

!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
      
!       do ii=1,Nquadrature

!           point_pbc_g((i-1)*Nquadrature+ii,:) = matmul(J0,gpoint(ii,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)

!       enddo
!   enddo

!   deallocate(i,ii)

! end subroutine gauss_points_pbc


! subroutine compute_centroid_of_elements(Ne,ElementCentroid)
!   integer,intent(in) :: Ne
!   double precision,dimension(:,:),allocatable,intent(inout) :: ElementCentroid
!   integer :: i,ii

!   allocate(ElementCentroid(Ne,3))
!   ElementCentroid=0.0d0
!   do i=1,Ne
!     do ii=1,4
!       ElementCentroid(i,:)=ElementCentroid(i,:)+point(ele(i,ii),:)
!     enddo
!     ElementCentroid(i,:)=ElementCentroid(i,:)/4.0d0
!   enddo

! end subroutine compute_centroid_of_elements



!   subroutine set_linkedlistAB(Nn,Ne,Nlocal,Nquadrature,nnza)

!     integer,intent(in) :: Nn,Ne,Nlocal,Nquadrature
!     integer,intent(out) :: nnza
!     integer :: i,m,n,k,im,in,ii,kk,l
!     complex(kind=(kind(1.0d0))) :: x,y
!     logical :: mtest
!     ! double precision, dimension(:,:),allocatable :: del_m,del_n
!     ! double precision, dimension(:), allocatable :: basis_m,basis_n
!     double precision :: A_temp,V_temp,ik,k2, x_real,y_real,x_imag,y_imag
!     double precision, dimension(:,:),allocatable :: Alocal



!     ! allocate(del_m(1:Nlocal,1:3))
!     ! allocate(del_n(1:Nlocal,1:3))
!     ! allocate(basis_m(1:Nlocal))
!     ! allocate(basis_n(1:Nlocal))


!   allocate(volume(1:Ne))

!     if (Nlocal==10) then

!       call mass_mat
    
!   ! do i=1,Ne

!   !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
    
!   !   ! call gaussian_integral
    
!   !   volume(i)=(Jdet)/6.0d0

!   !   do m=1,Nlocal
!   !       do n=1,Nlocal
!   !           A_temp=0
!   !           V_temp=0
!   !           ik=0.0d0
!   !           k2=0.0d0
!   !           do k=1,Nquadrature
!   !               call basis_p2_del(gpoint(k,:))
!   !               ! call basis_p2_del(gpoint(k,:))
!   !               ! call basis_p2(gpoint(k,:))
!   !               ! call basis_p2(gpoint(k,:))
!   !               A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:)))*gweight(k)
!   !               ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
!   !           enddo

!   !           x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
!   !           y_real=Jdet*p2_matrix(m,n)

!   !           x_imag=0.0d0
!   !           y_imag=0.0d0
            
!   !           x=cmplx(x_real,x_imag,8)
!   !           y=cmplx(y_real,y_imag,8)
            

            
!   !           mtest=.true.
!   !           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!   !           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
!   !           call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)


!   !       enddo
!   !   enddo

    

!   ! enddo


!       do i=1,Ne
!         do m=1,Nlocal
!           do n=1,Nlocal
!             mtest=.true.
!             if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!             if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
!           enddo
!         enddo
!       enddo

!       ii = 0
!       do i=1,Nn
!         ii=ii+neigh_AB(i)%size
!       enddo

!       nnza = ii

!       allocate(A(nnza))
!       allocate(B(nnza))
!       allocate(IA(Nn+1))
!       allocate(JA(nnza))

!       ii=0
!       do i=1,Nn
!         IA(i)=ii+1
!         do l=1,neigh_AB(i)%size
!           ii=ii+1
!           JA(ii)=neigh_AB(i)%get(l)
!         enddo
!       enddo
!       IA(Nn+1)=nnza+1

!       allocate(IA_pntrb(Nn+1))
!       allocate(IA_pntre(Nn+1))
!       IA_pntrb=IA(1:Nn)
!       IA_pntre=IA(2:Nn+1)

!       allocate(Alocal(Nlocal,Nlocal))
!       A=0.0d0
!       B=0.0d0

!       do i=1,Ne

!         call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
        
!         volume(i)=(Jdet)/6.0d0

!         Alocal(:,:)=0.0d0
!         do k=1,Nquadrature
!           call basis_p2_del(gpoint(k,:))
!           do m=1,Nlocal
!             do n=1,m!Nlocal
!               Alocal(m,n) = Alocal(m,n) + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:)))*gweight(k)
!             enddo
!           enddo
!         enddo

!         do m=1,Nlocal
!           do n=m+1,Nlocal
!              Alocal(m,n)=Alocal(n,m)
!           end do
!         end do

!         do m=1,Nlocal
!           im=ele(i,m)
!           do n=1,Nlocal
!             in=ele(i,n)
!             k=0
!             do kk=IA(im),IA(im+1)-1
!               if (JA(kk)==in) k=kk
!             enddo

!             if (k/=0) then
!               A(k)=A(k)+Alocal(m,n)*volume(i)
!               B(k)=B(k)+Jdet*p2_matrix(m,n)
!             end if
!           enddo
!         enddo

!       enddo

! else if (Nlocal==20) then

!   call mass_mat

!   ! do i=1,Ne

!   !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
    
!   !   ! call gaussian_integral
    
!   !   volume(i)=(Jdet)/6.0d0

!   !   do m=1,Nlocal
!   !       do n=1,Nlocal
!   !           A_temp=0
!   !           V_temp=0
!   !           ik=0.0d0
!   !           k2=0.0d0
!   !           do k=1,Nquadrature
!   !               call basis_p3_del(gpoint(k,:))
!   !               ! call basis_p2_del(gpoint(k,:))
!   !               ! call basis_p2(gpoint(k,:))
!   !               ! call basis_p2(gpoint(k,:))
!   !               A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
!   !               ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
!   !           enddo

!   !           x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
!   !           y_real=Jdet*p3_matrix(m,n)

!   !           x_imag=0.0d0
!   !           y_imag=0.0d0
            
!   !           x=cmplx(x_real,x_imag,8)
!   !           y=cmplx(y_real,y_imag,8)
            
!   !           mtest=.true.
!   !           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!   !           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
!   !           call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)

!   !           ! print *,i,m,n

!   !       enddo
!   !   enddo

!   ! enddo

!   do i=1,Ne
!     do m=1,Nlocal
!       do n=1,Nlocal
!         mtest=.true.
!         if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!         if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
!       enddo
!     enddo
!   enddo

!   ii = 0
!   do i=1,Nn
!     ii=ii+neigh_AB(i)%size
!   enddo

!   nnza = ii

!   allocate(A(nnza))
!   allocate(B(nnza))
!   allocate(IA(Nn+1))
!   allocate(JA(nnza))

!   ii=0
!   do i=1,Nn
!     IA(i)=ii+1
!     do l=1,neigh_AB(i)%size
!       ii=ii+1
!       JA(ii)=neigh_AB(i)%get(l)
!     enddo
!   enddo
!   IA(Nn+1)=nnza+1

!   allocate(IA_pntrb(Nn+1))
!   allocate(IA_pntre(Nn+1))
!   IA_pntrb=IA(1:Nn)
!   IA_pntre=IA(2:Nn+1)

!   allocate(Alocal(Nlocal,Nlocal))
!   A=0.0d0
!   B=0.0d0

!   do i=1,Ne

!     call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
    
!     volume(i)=(Jdet)/6.0d0

!     Alocal(:,:)=0.0d0
!     do k=1,Nquadrature
!       call basis_p3_del(gpoint(k,:))
!       do m=1,Nlocal
!         do n=1,m!Nlocal
!           Alocal(m,n) = Alocal(m,n) + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
!         enddo
!       enddo
!     enddo

!     do m=1,Nlocal
!       do n=m+1,Nlocal
!          Alocal(m,n)=Alocal(n,m)
!       end do
!     end do

!     do m=1,Nlocal
!       im=ele(i,m)
!       do n=1,Nlocal
!         in=ele(i,n)
!         k=0
!         do kk=IA(im),IA(im+1)-1
!           if (JA(kk)==in) k=kk
!         enddo

!         if (k/=0) then
!           A(k)=A(k)+Alocal(m,n)*volume(i)
!           B(k)=B(k)+Jdet*p3_matrix(m,n)
!         end if
!       enddo
!     enddo

!   enddo


! end if !!! p2/p3 selection

! ! print *,'toto'

!   ! deallocate(del_m)
!   ! deallocate(del_n)
!   ! deallocate(basis_m)
!   ! deallocate(basis_n)

! deallocate(Alocal)


! end subroutine set_linkedlistAB


! subroutine set_linkedlistAB_pbc(Nn,Nnn,Nnn_prime,Ne,Nee,Nlocal,Nquadrature,nnza)

!   integer,intent(in) :: Nn,Nnn,Nnn_prime,Ne,Nee,Nlocal,Nquadrature
!   integer,intent(out) :: nnza
!   integer :: i,m,n,k,im,in,ii,kk,l
!   complex(kind=(kind(1.0d0))) :: x,y
!   logical :: mtest
!   ! double precision, dimension(:,:),allocatable :: del_m,del_n
!   ! double precision, dimension(:), allocatable :: basis_m,basis_n
!   double precision :: A_temp,V_temp,ik,k2, x_real,y_real,x_imag,y_imag
!   double precision, dimension(:,:),allocatable :: Alocal



!   ! allocate(del_m(1:Nlocal,1:3))
!   ! allocate(del_n(1:Nlocal,1:3))
!   ! allocate(basis_m(1:Nlocal))
!   ! allocate(basis_n(1:Nlocal))


!   allocate(volume(1:Ne))

!   if (Nlocal==10) then

!     call mass_mat


!     do i=1,Ne
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))

!           ! if (ele(i,m)<=Nnn-Nnn_prime) mtest=.true.
!           ! if (neigh_AB(ele(i,m)+Nnn_prime)%find(ele(i,n)))  mtest=.false.
!           ! if (mtest) call neigh_AB(ele_prime(i,m)+Nnn_prime)%insert(ele(i,n))

!           ! if ((ele(i,m)>Nnn_prime).and.(ele(i,m)<=Nnn)) mtest=.true.
!           ! if (neigh_AB(ele(i,m)-Nnn_prime)%find(ele(i,n)))  mtest=.false.
!           ! if (mtest) call neigh_AB(ele_prime(i,m)-Nnn_prime)%insert(ele(i,n))

!         enddo
!       enddo
!     enddo

!     do i=1,Nee
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele_prime(i,m))%find(ele_prime(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele_prime(i,m))%insert(ele_prime(i,n))
!         enddo
!       enddo
!     enddo

!     do i=1,Nee
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele_prime2(i,m))%find(ele_prime2(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele_prime2(i,m))%insert(ele_prime2(i,n))
!         enddo
!       enddo
!     enddo


!     do i=1,Nnn-Nnn_prime
!       do ii=1,Nnn-Nnn_prime
!         mtest=.true.
!         if (neigh_AB(i)%find(ii))  mtest=.false.
!         if (mtest) call neigh_AB(i)%insert(ii)
!       enddo
!     enddo




!     ii = 0
!     do i=1,Nn
!       ii=ii+neigh_AB(i)%size
!     enddo

!     nnza = ii

!     allocate(A(nnza))
!     allocate(B(nnza))
!     allocate(IA(Nn+1))
!     allocate(JA(nnza))

!     ii=0
!     do i=1,Nn
!       IA(i)=ii+1
!       do l=1,neigh_AB(i)%size
!         ii=ii+1
!         JA(ii)=neigh_AB(i)%get(l)
!       enddo
!     enddo
!     IA(Nn+1)=nnza+1

!     allocate(IA_pntrb(Nn+1))
!     allocate(IA_pntre(Nn+1))
!     IA_pntrb=IA(1:Nn)
!     IA_pntre=IA(2:Nn+1)

!     allocate(Alocal(Nlocal,Nlocal))
!     A=0.0d0
!     B=0.0d0

!     do i=1,Ne

!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
      
!       volume(i)=(Jdet)/6.0d0

!       Alocal(:,:)=0.0d0
!       do k=1,Nquadrature
!         call basis_p2_del(gpoint(k,:))
!         do m=1,Nlocal
!           do n=1,m!Nlocal
!             Alocal(m,n) = Alocal(m,n) + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:)))*gweight(k)
!           enddo
!         enddo
!       enddo

!       do m=1,Nlocal
!         do n=m+1,Nlocal
!            Alocal(m,n)=Alocal(n,m)
!         end do
!       end do

!       do m=1,Nlocal
!         im=ele(i,m)
!         do n=1,Nlocal
!           in=ele(i,n)
!           k=0
!           do kk=IA(im),IA(im+1)-1
!             if (JA(kk)==in) k=kk
!           enddo

!           if (k/=0) then
!             A(k)=A(k)+Alocal(m,n)*volume(i)
!             B(k)=B(k)+Jdet*p2_matrix(m,n)
!           end if
!         enddo
!       enddo

!     enddo

! else if (Nlocal==20) then


!   call mass_mat


!     do i=1,Ne
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))

!           ! if (ele(i,m)<=Nnn-Nnn_prime) mtest=.true.
!           ! if (neigh_AB(ele(i,m)+Nnn_prime)%find(ele(i,n)))  mtest=.false.
!           ! if (mtest) call neigh_AB(ele_prime(i,m)+Nnn_prime)%insert(ele(i,n))

!           ! if ((ele(i,m)>Nnn_prime).and.(ele(i,m)<=Nnn)) mtest=.true.
!           ! if (neigh_AB(ele(i,m)-Nnn_prime)%find(ele(i,n)))  mtest=.false.
!           ! if (mtest) call neigh_AB(ele_prime(i,m)-Nnn_prime)%insert(ele(i,n))

!         enddo
!       enddo
!     enddo

!     do i=1,Nee
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele_prime(i,m))%find(ele_prime(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele_prime(i,m))%insert(ele_prime(i,n))
!         enddo
!       enddo
!     enddo

!     do i=1,Nee
!       do m=1,Nlocal
!         do n=1,Nlocal
!           mtest=.true.
!           if (neigh_AB(ele_prime2(i,m))%find(ele_prime2(i,n)))  mtest=.false.
!           if (mtest) call neigh_AB(ele_prime2(i,m))%insert(ele_prime2(i,n))
!         enddo
!       enddo
!     enddo


!     do i=1,Nnn-Nnn_prime
!       do ii=1,Nnn-Nnn_prime
!         mtest=.true.
!         if (neigh_AB(i)%find(ii))  mtest=.false.
!         if (mtest) call neigh_AB(i)%insert(ii)
!       enddo
!     enddo




!     ii = 0
!     do i=1,Nn
!       ii=ii+neigh_AB(i)%size
!     enddo

!     nnza = ii

!     allocate(A(nnza))
!     allocate(B(nnza))
!     allocate(IA(Nn+1))
!     allocate(JA(nnza))

!     ii=0
!     do i=1,Nn
!       IA(i)=ii+1
!       do l=1,neigh_AB(i)%size
!         ii=ii+1
!         JA(ii)=neigh_AB(i)%get(l)
!       enddo
!     enddo
!     IA(Nn+1)=nnza+1

!     allocate(IA_pntrb(Nn+1))
!     allocate(IA_pntre(Nn+1))
!     IA_pntrb=IA(1:Nn)
!     IA_pntre=IA(2:Nn+1)

!     allocate(Alocal(Nlocal,Nlocal))
!     A=0.0d0
!     B=0.0d0

!     do i=1,Ne

!       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
      
!       volume(i)=(Jdet)/6.0d0

!       Alocal(:,:)=0.0d0
!       do k=1,Nquadrature
!         call basis_p3_del(gpoint(k,:))
!         do m=1,Nlocal
!           do n=1,m!Nlocal
!             Alocal(m,n) = Alocal(m,n) + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
!           enddo
!         enddo
!       enddo

!       do m=1,Nlocal
!         do n=m+1,Nlocal
!            Alocal(m,n)=Alocal(n,m)
!         end do
!       end do

!       do m=1,Nlocal
!         im=ele(i,m)
!         do n=1,Nlocal
!           in=ele(i,n)
!           k=0
!           do kk=IA(im),IA(im+1)-1
!             if (JA(kk)==in) k=kk
!           enddo

!           if (k/=0) then
!             A(k)=A(k)+Alocal(m,n)*volume(i)
!             B(k)=B(k)+Jdet*p3_matrix(m,n)
!           end if
!         enddo
!       enddo

!     enddo

! ! call mass_mat

! ! ! do i=1,Ne

! ! !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
  
! ! !   ! call gaussian_integral
  
! ! !   volume(i)=(Jdet)/6.0d0

! ! !   do m=1,Nlocal
! ! !       do n=1,Nlocal
! ! !           A_temp=0
! ! !           V_temp=0
! ! !           ik=0.0d0
! ! !           k2=0.0d0
! ! !           do k=1,Nquadrature
! ! !               call basis_p3_del(gpoint(k,:))
! ! !               ! call basis_p2_del(gpoint(k,:))
! ! !               ! call basis_p2(gpoint(k,:))
! ! !               ! call basis_p2(gpoint(k,:))
! ! !               A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
! ! !               ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
! ! !           enddo

! ! !           x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! ! !           y_real=Jdet*p3_matrix(m,n)

! ! !           x_imag=0.0d0
! ! !           y_imag=0.0d0
          
! ! !           x=cmplx(x_real,x_imag,8)
! ! !           y=cmplx(y_real,y_imag,8)
          
! ! !           mtest=.true.
! ! !           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! ! !           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! ! !           call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)

! ! !           ! print *,i,m,n

! ! !       enddo
! ! !   enddo

! ! ! enddo

! ! do i=1,Ne
! !   do m=1,Nlocal
! !     do n=1,Nlocal
! !       mtest=.true.
! !       if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !       if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! !     enddo
! !   enddo
! ! enddo

! ! ii = 0
! ! do i=1,Nn
! !   ii=ii+neigh_AB(i)%size
! ! enddo

! ! nnza = ii

! ! allocate(A(nnza))
! ! allocate(B(nnza))
! ! allocate(IA(Nn+1))
! ! allocate(JA(nnza))

! ! ii=0
! ! do i=1,Nn
! !   IA(i)=ii+1
! !   do l=1,neigh_AB(i)%size
! !     ii=ii+1
! !     JA(ii)=neigh_AB(i)%get(l)
! !   enddo
! ! enddo
! ! IA(Nn+1)=nnza+1

! ! allocate(IA_pntrb(Nn+1))
! ! allocate(IA_pntre(Nn+1))
! ! IA_pntrb=IA(1:Nn)
! ! IA_pntre=IA(2:Nn+1)

! ! allocate(Alocal(Nlocal,Nlocal))
! ! A=0.0d0
! ! B=0.0d0

! ! do i=1,Ne

! !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
  
! !   volume(i)=(Jdet)/6.0d0

! !   Alocal(:,:)=0.0d0
! !   do k=1,Nquadrature
! !     call basis_p3_del(gpoint(k,:))
! !     do m=1,Nlocal
! !       do n=1,m!Nlocal
! !         Alocal(m,n) = Alocal(m,n) + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
! !       enddo
! !     enddo
! !   enddo

! !   do m=1,Nlocal
! !     do n=m+1,Nlocal
! !        Alocal(m,n)=Alocal(n,m)
! !     end do
! !   end do

! !   do m=1,Nlocal
! !     im=ele(i,m)
! !     do n=1,Nlocal
! !       in=ele(i,n)
! !       k=0
! !       do kk=IA(im),IA(im+1)-1
! !         if (JA(kk)==in) k=kk
! !       enddo

! !       if (k/=0) then
! !         A(k)=A(k)+Alocal(m,n)*volume(i)
! !         B(k)=B(k)+Jdet*p3_matrix(m,n)
! !       end if
! !     enddo
! !   enddo

! ! enddo


! end if !!! p2/p3 selection

! ! print *,'toto'

! ! deallocate(del_m)
! ! deallocate(del_n)
! ! deallocate(basis_m)
! ! deallocate(basis_n)

! deallocate(Alocal)


! end subroutine set_linkedlistAB_pbc



! ! subroutine set_linkedlistC(Ne,Nlocal,Nquadrature,orbital)

! !   integer,intent(in) :: Ne,Nlocal,Nquadrature,orbital
! !   integer :: i,m,n,k
! !   complex(kind=(kind(1.0d0))) :: x,y
! !   logical :: mtest
! !   ! double precision, dimension(:,:),allocatable :: del_m,del_n
! !   ! double precision, dimension(:), allocatable :: basis_m,basis_n
! !   double precision :: A_temp,C_temp,ik,k2, x_real,y_real,x_imag,y_imag



! !   ! allocate(del_m(1:Nlocal,1:3))
! !   ! allocate(del_n(1:Nlocal,1:3))
! !   ! allocate(basis_m(1:Nlocal))
! !   ! allocate(basis_n(1:Nlocal))


! ! ! allocate(volume(1:Ne))

! !   call mass_mat

! ! do i=1,Ne

! !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
  
! !   ! call gaussian_integral
  
! !   ! volume(i)=(Jdet)/6.0d0

! !   do m=1,Nlocal
! !       do n=1,Nlocal
! !           A_temp=0.0d0
! !           C_temp=0.0d0
! !           ik=0.0d0
! !           k2=0.0d0
! !           do k=1,Nquadrature
! !               ! call basis_p2_del(gpoint(k,:))
! !               ! call basis_p2_del(gpoint(k,:))
! !               ! call basis_p2(gpoint(k,:))
! !               call basis_p2(gpoint(k,:))
! !               ! A_temp = A_temp + dot_product(matmul(Jit,del_m(m,:)),matmul(Jit,del_n(n,:)))*gweight(k)
! !               ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
    
! !               C_temp = C_temp + psi_GW_g((i-1)*Nquadrature+k,orbital)*phi_p2(m)*phi_p2(n)*gweight(k)
! !           enddo

! !           x_real=C_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! !           y_real=0.0d0!Jdet*p2_matrix(m,n)

! !           x_imag=0.0d0
! !           y_imag=0.0d0
          
! !           x=cmplx(x_real,x_imag,8)
! !           y=cmplx(y_real,y_imag,8)
          

          
! !           mtest=.true.
! !           if (neigh_C(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !           if (mtest) call neigh_C(ele(i,m))%insert(ele(i,n))
! !           call neigh_C(ele(i,m))%insertAB(ele(i,n),x,y)


! !       enddo
! !   enddo

! ! enddo

! ! ! deallocate(del_m)
! ! ! deallocate(del_n)
! ! ! deallocate(basis_m)
! ! ! deallocate(basis_n)



! ! end subroutine set_linkedlistC


! ! subroutine set_linkedlistAB_efem(Nn,Ne,Nlocal,Nquadrature,Nquadrature_efem,at_c,r0,t,Z)

! !   integer,intent(in) :: Nn,Ne,Nlocal,Nquadrature,Nquadrature_efem
! !   double precision, intent(in) :: r0,t,Z
! !   double precision,dimension(1:3),intent(in) :: at_c
! !   integer :: i,m,n,k,ii,kk
! !   complex(kind=(kind(1.0d0))) :: x,y
! !   logical :: mtest
! !   ! double precision, dimension(:,:),allocatable :: del_m,del_n
! !   ! double precision, dimension(:), allocatable :: basis_m,basis_n
! !   double precision :: A_temp,V_temp,ik,k2, x_real,y_real,x_imag,y_imag
! !   double precision,dimension(:),allocatable :: location,gweight_temp
! !   double precision,dimension(:,:),allocatable :: gpoint_temp
  
  
! !   allocate(location(3))

! !   if (Nquadrature_efem==45) then
! !     call gaussian_integral45
! !     allocate(gweight_temp(45))
! !     allocate(gpoint_temp(45,3))
! !     gweight_temp(:)=gweight45(:)
! !     gpoint_temp(:,:)=gpoint45(:,:)
! !   else if (Nquadrature_efem==31) then
! !     call gaussian_integral31
! !     allocate(gweight_temp(31))
! !     allocate(gpoint_temp(31,3))
! !     gweight_temp(:)=gweight31(:)
! !     gpoint_temp(:,:)=gpoint31(:,:)
! !   else if (Nquadrature_efem==24) then
! !     call gaussian_integral24
! !     allocate(gweight_temp(24))
! !     allocate(gpoint_temp(24,3))
! !     gweight_temp(:)=gweight24(:)
! !     gpoint_temp(:,:)=gpoint24(:,:)
! !   else if (Nquadrature_efem==15) then
! !     call gaussian_integral15
! !     allocate(gweight_temp(15))
! !     allocate(gpoint_temp(15,3))
! !     gweight_temp(:)=gweight15(:)
! !     gpoint_temp(:,:)=gpoint15(:,:)
! !   else if (Nquadrature_efem==14) then
! !     call gaussian_integral14
! !     allocate(gweight_temp(14))
! !     allocate(gpoint_temp(14,3))
! !     gweight_temp(:)=gweight14(:)
! !     gpoint_temp(:,:)=gpoint14(:,:)
! !   else if (Nquadrature_efem==11) then
! !     call gaussian_integral
! !     allocate(gweight_temp(11))
! !     allocate(gpoint_temp(11,3))
! !     gweight_temp(:)=gweight(:)
! !     gpoint_temp(:,:)=gpoint(:,:)
! !   end if


! !   ! allocate(del_m(1:Nlocal,1:3))
! !   ! allocate(del_n(1:Nlocal,1:3))
! !   ! allocate(basis_m(1:Nlocal))
! !   ! allocate(basis_n(1:Nlocal))


! ! allocate(volume(1:Ne))

! !   if (Nlocal==10) then
  
! ! do i=1,Ne

! !   kk=0
! !   do ii=1,Nlocal
! !     if (ele(i,ii)==9) kk=kk+1
! !   enddo

! !   if (kk==0) then

! !   call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
! !   call mass_mat
! !   call gaussian_integral
  
! !   volume(i)=(Jdet)/6.0d0

! !   do m=1,Nlocal
! !       do n=1,Nlocal
! !           A_temp=0
! !           V_temp=0
! !           ik=0.0d0
! !           k2=0.0d0
! !           do k=1,Nquadrature
! !               call basis_p2_del(gpoint(k,:))
! !               ! call basis_p2_del(gpoint(k,:))
! !               ! call basis_p2(gpoint(k,:))
! !               ! call basis_p2(gpoint(k,:))
! !               A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:)))*gweight(k)
! !               ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
! !           enddo

! !           x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! !           y_real=Jdet*p2_matrix(m,n)

! !           x_imag=0.0d0
! !           y_imag=0.0d0
          
! !           x=cmplx(x_real,x_imag,8)
! !           y=cmplx(y_real,y_imag,8)
          

          
! !           mtest=.true.
! !           if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !           if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! !           call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)


! !       enddo
! !   enddo

! !   else 

! !     ! print *,i

! !       call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
! !       call mass_mat
! !       call gaussian_integral
! !       ! call gaussian_integral45
      
! !       volume(i)=(Jdet)/6.0d0

! !       do m=1,Nlocal
! !           do n=1,Nlocal
! !               A_temp=0.0d0
! !               do k=1,Nquadrature_efem
! !                   call basis_p2_del(gpoint_temp(k,:))
! !                   A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:)),matmul(Jit,phi_p2_del(n,:)))*gweight_temp(k)
! !               enddo

! !               x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! !               y_real=Jdet*p2_matrix(m,n)
! !               x_imag=0.0d0
! !               y_imag=0.0d0
! !               x=cmplx(x_real,x_imag,8)
! !               y=cmplx(y_real,y_imag,8)
! !               mtest=.true.
! !               if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !               if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! !               call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)
! !           enddo
! !       enddo

! !       do m=1,Nlocal
! !           do n=1,Nlocal

! !               A_temp=0.0d0
! !               do k=1,Nquadrature_efem
! !                   call basis_p2_del(gpoint_temp(k,:)) 
! !                   location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                   ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                   ! call efem_basis_grad(location,at_c,Z,r0) 
! !                   call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                   call efem_basis_grad(location,at_c,Z,r0,t) 
! !                   A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:)*efem_phi(1)+phi_p2(m)*efem_phi_grad(1,:))&
! !                                               ,matmul(Jit,phi_p2_del(n,:)*efem_phi(1)+phi_p2(n)*efem_phi_grad(1,:)))*gweight_temp(k)
! !               enddo

! !               x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0

              
! !               V_temp=0.d00
! !               do k=1,Nquadrature_efem
! !                 call basis_p2(gpoint_temp(k,:))
! !                 location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                 ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                 call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                 V_temp=V_temp+efem_phi(1)*phi_p2(m)*efem_phi(1)*phi_p2(n)*gweight_temp(k)
! !               enddo

! !               y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 


! !               x_imag=0.0d0
! !               y_imag=0.0d0
! !               x=cmplx(x_real,x_imag,8)
! !               y=cmplx(y_real,y_imag,8)
! !               mtest=.true.
! !               if (neigh_AB(enriched_ele(i,m))%find(enriched_ele(i,n)))  mtest=.false.
! !               if (mtest) call neigh_AB(enriched_ele(i,m))%insert(enriched_ele(i,n))
! !               call neigh_AB(enriched_ele(i,m))%insertAB(enriched_ele(i,n),x,y)
! !           enddo
! !       enddo



! !       do m=1,Nlocal
! !         do n=1,Nlocal

! !             A_temp=0.0d0
! !             do k=1,Nquadrature_efem
! !                 call basis_p2_del(gpoint_temp(k,:)) 
! !                 location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                 ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                 ! call efem_basis_grad(location,at_c,Z,r0) 
! !                 call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                 call efem_basis_grad(location,at_c,Z,r0,t) 
! !                 A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:)*efem_phi(1)+phi_p2(m)*efem_phi_grad(1,:))&
! !                                              ,matmul(Jit,phi_p2_del(n,:)))*gweight_temp(k)
! !             enddo

! !             x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0

            
! !             V_temp=0.d00
! !             do k=1,Nquadrature_efem
! !               call basis_p2(gpoint_temp(k,:))
! !               location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !               ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !               call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !               V_temp=V_temp+efem_phi(1)*phi_p2(m)*phi_p2(n)*gweight_temp(k)
! !             enddo

! !             y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 


! !             x_imag=0.0d0
! !             y_imag=0.0d0
! !             x=cmplx(x_real,x_imag,8)
! !             y=cmplx(y_real,y_imag,8)
! !             mtest=.true.
! !             if (neigh_AB(enriched_ele(i,m))%find(ele(i,n)))  mtest=.false.
! !             if (mtest) call neigh_AB(enriched_ele(i,m))%insert(ele(i,n))
! !             call neigh_AB(enriched_ele(i,m))%insertAB(ele(i,n),x,y)
! !         enddo
! !     enddo


! !     do m=1,Nlocal
! !       do n=1,Nlocal

! !           A_temp=0.0d0
! !           do k=1,Nquadrature_efem
! !               call basis_p2_del(gpoint_temp(k,:)) 
! !               location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !               ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !               ! call efem_basis_grad(location,at_c,Z,r0) 
! !               call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !               call efem_basis_grad(location,at_c,Z,r0,t) 
! !               A_temp = A_temp + dot_product(matmul(Jit,phi_p2_del(m,:))&
! !                                            ,matmul(Jit,phi_p2_del(n,:)*efem_phi(1)+phi_p2(n)*efem_phi_grad(1,:)))*gweight_temp(k)
! !           enddo

! !           x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0

          
! !           V_temp=0.d00
! !           do k=1,Nquadrature_efem
! !             call basis_p2(gpoint_temp(k,:))
! !             location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !             ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !             call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !             V_temp=V_temp+phi_p2(m)*efem_phi(1)*phi_p2(n)*gweight_temp(k)
! !           enddo

! !           y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 


! !           x_imag=0.0d0
! !           y_imag=0.0d0
! !           x=cmplx(x_real,x_imag,8)
! !           y=cmplx(y_real,y_imag,8)
! !           mtest=.true.
! !           if (neigh_AB(ele(i,m))%find(enriched_ele(i,n)))  mtest=.false.
! !           if (mtest) call neigh_AB(ele(i,m))%insert(enriched_ele(i,n))
! !           call neigh_AB(ele(i,m))%insertAB(enriched_ele(i,n),x,y)
! !       enddo
! !   enddo


! !   end if

! ! enddo

! ! ! print *,'done'




! ! else if (Nlocal==20) then

! !   do i=1,Ne

! !     kk=0
! !     do ii=1,Nlocal
! !       if (ele(i,ii)==9) kk=kk+1
! !     enddo
  
! !     if (kk==0) then
  
! !     call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
! !     call mass_mat
! !     call gaussian_integral
    
! !     volume(i)=(Jdet)/6.0d0
  
! !     do m=1,Nlocal
! !         do n=1,Nlocal
! !             A_temp=0
! !             V_temp=0
! !             ik=0.0d0
! !             k2=0.0d0
! !             do k=1,Nquadrature
! !                 call basis_p3_del(gpoint(k,:))
! !                 ! call basis_p2_del(gpoint(k,:))
! !                 ! call basis_p2(gpoint(k,:))
! !                 ! call basis_p2(gpoint(k,:))
! !                 A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight(k)
! !                 ! V_temp0 = V_temp0 + potential9990(i0,k0)*basis_m0(m0)*basis_n0(n0)*gweight(k0)
! !             enddo
  
! !             x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! !             y_real=Jdet*p3_matrix(m,n)
  
! !             x_imag=0.0d0
! !             y_imag=0.0d0
            
! !             x=cmplx(x_real,x_imag,8)
! !             y=cmplx(y_real,y_imag,8)
            
  
            
! !             mtest=.true.
! !             if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !             if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! !             call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)
  
  
! !         enddo
! !     enddo
  
! !     else 
  
! !       ! print *,i
  
! !         call jacobian(ele(i,1),ele(i,2),ele(i,3),ele(i,4))
! !         call mass_mat
! !         call gaussian_integral
! !         call gaussian_integral45
        
! !         volume(i)=(Jdet)/6.0d0
  
! !         do m=1,Nlocal
! !             do n=1,Nlocal
! !                 A_temp=0.0d0
! !                 do k=1,Nquadrature_efem
! !                     call basis_p3_del(gpoint_temp(k,:))
! !                     A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)),matmul(Jit,phi_p3_del(n,:)))*gweight_temp(k)
! !                 enddo
  
! !                 x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
! !                 y_real=Jdet*p3_matrix(m,n)
! !                 x_imag=0.0d0
! !                 y_imag=0.0d0
! !                 x=cmplx(x_real,x_imag,8)
! !                 y=cmplx(y_real,y_imag,8)
! !                 mtest=.true.
! !                 if (neigh_AB(ele(i,m))%find(ele(i,n)))  mtest=.false.
! !                 if (mtest) call neigh_AB(ele(i,m))%insert(ele(i,n))
! !                 call neigh_AB(ele(i,m))%insertAB(ele(i,n),x,y)
! !             enddo
! !         enddo
  
! !         do m=1,Nlocal
! !             do n=1,Nlocal
  
! !                 A_temp=0.0d0
! !                 do k=1,Nquadrature_efem
! !                     call basis_p3_del(gpoint_temp(k,:)) 
! !                     location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                     ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                     ! call efem_basis_grad(location,at_c,Z,r0) 
! !                     call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                     call efem_basis_grad(location,at_c,Z,r0,t) 
! !                     A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)*efem_phi(1)+phi_p3(m)*efem_phi_grad(1,:))&
! !                                               ,matmul(Jit,phi_p3_del(n,:)*efem_phi(1)+phi_p3(n)*efem_phi_grad(1,:)))*gweight_temp(k)
! !                 enddo
  
! !                 x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
  
                
! !                 V_temp=0.d00
! !                 do k=1,Nquadrature_efem
! !                   call basis_p3(gpoint_temp(k,:))
! !                   location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                   ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                   call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                   V_temp=V_temp+efem_phi(1)*phi_p3(m)*efem_phi(1)*phi_p3(n)*gweight_temp(k)
! !                 enddo
  
! !                 y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 
  
  
! !                 x_imag=0.0d0
! !                 y_imag=0.0d0
! !                 x=cmplx(x_real,x_imag,8)
! !                 y=cmplx(y_real,y_imag,8)
! !                 mtest=.true.
! !                 if (neigh_AB(enriched_ele(i,m))%find(enriched_ele(i,n)))  mtest=.false.
! !                 if (mtest) call neigh_AB(enriched_ele(i,m))%insert(enriched_ele(i,n))
! !                 call neigh_AB(enriched_ele(i,m))%insertAB(enriched_ele(i,n),x,y)
! !             enddo
! !         enddo
  
  
  
! !         do m=1,Nlocal
! !           do n=1,Nlocal
  
! !               A_temp=0.0d0
! !               do k=1,Nquadrature_efem
! !                   call basis_p3_del(gpoint_temp(k,:)) 
! !                   location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                   ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                   ! call efem_basis_grad(location,at_c,Z,r0)
! !                   call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                   call efem_basis_grad(location,at_c,Z,r0,t) 
! !                   A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:)*efem_phi(1)+phi_p3(m)*efem_phi_grad(1,:))&
! !                                                ,matmul(Jit,phi_p3_del(n,:)))*gweight_temp(k)
! !               enddo
  
! !               x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
  
              
! !               V_temp=0.d00
! !               do k=1,Nquadrature_efem
! !                 call basis_p3(gpoint_temp(k,:))
! !                 location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                 ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                 call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                 V_temp=V_temp+efem_phi(1)*phi_p3(m)*phi_p3(n)*gweight_temp(k)
! !               enddo
  
! !               y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 
  
  
! !               x_imag=0.0d0
! !               y_imag=0.0d0
! !               x=cmplx(x_real,x_imag,8)
! !               y=cmplx(y_real,y_imag,8)
! !               mtest=.true.
! !               if (neigh_AB(enriched_ele(i,m))%find(ele(i,n)))  mtest=.false.
! !               if (mtest) call neigh_AB(enriched_ele(i,m))%insert(ele(i,n))
! !               call neigh_AB(enriched_ele(i,m))%insertAB(ele(i,n),x,y)
! !           enddo
! !       enddo
  
  
! !       do m=1,Nlocal
! !         do n=1,Nlocal
  
! !             A_temp=0.0d0
! !             do k=1,Nquadrature_efem
! !                 call basis_p3_del(gpoint_temp(k,:)) 
! !                 location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !                 ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !                 ! call efem_basis_grad(location,at_c,Z,r0) 
! !                 call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !                 call efem_basis_grad(location,at_c,Z,r0,t) 
! !                 A_temp = A_temp + dot_product(matmul(Jit,phi_p3_del(m,:))&
! !                                              ,matmul(Jit,phi_p3_del(n,:)*efem_phi(1)+phi_p3(n)*efem_phi_grad(1,:)))*gweight_temp(k)
! !             enddo
  
! !             x_real=A_temp*(Jdet)/6.0d0!+V_temp0*(Jdet)/6.0d0
  
            
! !             V_temp=0.d00
! !             do k=1,Nquadrature_efem
! !               call basis_p3(gpoint_temp(k,:))
! !               location = matmul(J0,gpoint_temp(k,:))+(/point(ele(i,1),1),point(ele(i,1),2),point(ele(i,1),3)/)
! !               ! call efem_psi_1s_truncated(location,at_c,Z,r0)
! !               call efem_psi_1s_truncated(location,at_c,Z,r0,t)
! !               V_temp=V_temp+phi_p3(m)*efem_phi(1)*phi_p3(n)*gweight_temp(k)
! !             enddo
  
! !             y_real=Jdet*V_temp/6.0d0 !!!!!!! new basis 
  
  
! !             x_imag=0.0d0
! !             y_imag=0.0d0
! !             x=cmplx(x_real,x_imag,8)
! !             y=cmplx(y_real,y_imag,8)
! !             mtest=.true.
! !             if (neigh_AB(ele(i,m))%find(enriched_ele(i,n)))  mtest=.false.
! !             if (mtest) call neigh_AB(ele(i,m))%insert(enriched_ele(i,n))
! !             call neigh_AB(ele(i,m))%insertAB(enriched_ele(i,n),x,y)
! !         enddo
! !     enddo
  
  
! !     end if
  
! !   enddo

! ! end if !!! p2/p3 selection


! ! deallocate(location)
! ! deallocate(gweight_temp)
! ! deallocate(gpoint_temp)


! ! ! print *,'toto'

! ! ! deallocate(del_m)
! ! ! deallocate(del_n)
! ! ! deallocate(basis_m)
! ! ! deallocate(basis_n)


! ! end subroutine set_linkedlistAB_efem








! ! subroutine efem_basis_grad(xyz,location,Z,r0,t)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0,t
! !   double precision :: r,pi,f
! !   double precision,dimension(:),allocatable :: local_location

! !   pi=4.0d0*atan(1.0d0)

! !   call efem_psi_1s_grad(xyz,location,Z,r0,t)
! !   call truncationfunction_h_grad(xyz,location,r0,t)

! !   allocate(local_location(3))

! !   local_location = (/0.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)
! !   else
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(1,1:3)
! !   end if


! !   local_location = (/1.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(2,1:3) = efem_1s_grad(2,1:3)
! !   else
! !     efem_phi_grad(2,1:3) = efem_1s_grad(2,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(2,1:3)
! !   end if

! !   local_location = (/0.0d0,1.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(3,1:3) = efem_1s_grad(3,1:3)
! !   else
! !     efem_phi_grad(3,1:3) = efem_1s_grad(3,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(3,1:3)
! !   end if

! !   local_location = (/0.0d0,0.0d0,1.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(4,1:3) = efem_1s_grad(4,1:3)
! !   else
! !     efem_phi_grad(4,1:3) = efem_1s_grad(4,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(4,1:3)
! !   end if



! ! end subroutine efem_basis_grad






! ! subroutine efem_psi_1s_grad(xyz,location,Z,r0,t)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0,t
! !   double precision :: r,pi,f
! !   double precision,dimension(:),allocatable :: local_location

! !   pi=4.0d0*atan(1.0d0)

! !   allocate(local_location(3))

! !   local_location = (/0.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   efem_1s_grad(1,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)+local_location(1)-xyz(1))/r,&
! !                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)+local_location(2)-xyz(2))/r,&
! !                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)+local_location(3)-xyz(3))/r/)

! !   local_location = (/1.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)
  
! !   efem_1s_grad(2,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)+local_location(1)-xyz(1))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)+local_location(2)-xyz(2))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)+local_location(3)-xyz(3))/r/)

! !   local_location = (/0.0d0,1.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   efem_1s_grad(3,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)+local_location(1)-xyz(1))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)+local_location(2)-xyz(2))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)+local_location(3)-xyz(3))/r/)

! !   local_location = (/0.0d0,0.0d0,1.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   efem_1s_grad(4,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)+local_location(1)-xyz(1))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)+local_location(2)-xyz(2))/r,&
! !                        Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)+local_location(3)-xyz(3))/r/)

! ! end subroutine efem_psi_1s_grad


! ! subroutine truncationfunction_h_grad(xyz,location,r0,t)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: r0,t
! !   double precision :: r,r_tilde,u1,u2
! !   double precision,dimension(:),allocatable :: local_location

! !   allocate(local_location(3))


! !     local_location(1:3) = (/0.0d0,0.0d0,0.0d0/)

! !     r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                                 +(xyz(3)-location(3)-local_location(3))**2)

! !     r_tilde = 1.0d0-t*(r-r0)/r0

! !     u1 = truncationfunction_u(r_tilde)
! !     u2 = truncationfunction_u(1.0d0-r_tilde)

! !     h_grad(1,1:3) = (/u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(1)+local_location(1)-xyz(1))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(2)+local_location(2)-xyz(2))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(3)+local_location(3)-xyz(3))/r/)

  

! !     local_location(1:3) = (/1.0d0,0.0d0,0.0d0/)
    
! !     r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                                 +(xyz(3)-location(3)-local_location(3))**2)

! !     r_tilde = 1.0d0-t*(r-r0)/r0

! !     u1 = truncationfunction_u(r_tilde)
! !     u2 = truncationfunction_u(1.0d0-r_tilde)

! !     h_grad(2,1:3) = (/u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(1)+local_location(1)-xyz(1))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(2)+local_location(2)-xyz(2))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(3)+local_location(3)-xyz(3))/r/)

  

! !     local_location(1:3) = (/0.0d0,1.0d0,0.0d0/)
    
! !     r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                                 +(xyz(3)-location(3)-local_location(3))**2)

! !     r_tilde = 1.0d0-t*(r-r0)/r0

! !     u1 = truncationfunction_u(r_tilde)
! !     u2 = truncationfunction_u(1.0d0-r_tilde)

! !     h_grad(3,1:3) = (/u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(1)+local_location(1)-xyz(1))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(2)+local_location(2)-xyz(2))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(3)+local_location(3)-xyz(3))/r/)



! !     local_location(1:3) = (/0.0d0,0.0d0,1.0d0/)
    
! !     r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                                 +(xyz(3)-location(3)-local_location(3))**2)

! !     r_tilde = 1.0d0-t*(r-r0)/r0

! !     u1 = truncationfunction_u(r_tilde)
! !     u2 = truncationfunction_u(1.0d0-r_tilde)

! !     h_grad(4,1:3) = (/u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(1)+local_location(1)-xyz(1))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(2)+local_location(2)-xyz(2))/r,&
! !                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
! !                       *(location(3)+local_location(3)-xyz(3))/r/)



! ! end subroutine truncationfunction_h_grad




! ! subroutine efem_psi_1s_truncated(xyz,location,Z,r0,t)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0,t
! !   double precision :: r,pi,f
! !   double precision,dimension(:),allocatable :: local_location

! !   pi=4.0d0*atan(1.0d0)

! !   allocate(local_location(3))

! !   local_location = (/0.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)
! !   efem_phi(1) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,local_location,r0,t)

! !   local_location = (/1.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)
! !   efem_phi(2) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,local_location,r0,t)

! !   local_location = (/0.0d0,1.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)
! !   efem_phi(3) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,local_location,r0,t)

! !   local_location = (/0.0d0,0.0d0,1.0d0/)
! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)
! !   efem_phi(4) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,local_location,r0,t)

! !   deallocate(local_location)

! ! end subroutine efem_psi_1s_truncated

! ! function truncationfunction_h(xyz,location,local_location,r0,t) result(h)
! !   double precision,dimension(:),intent(in) :: xyz,location,local_location
! !   double precision,intent(in)  :: r0,t
! !   double precision :: r,r_tilde,h,u1,u2

! !   r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !                               +(xyz(3)-location(3)-local_location(3))**2)

! !   r_tilde = 1.0d0-t*(r-r0)/r0

! !   u1 = truncationfunction_u(r_tilde)
! !   u2 = truncationfunction_u(1.0d0-r_tilde)

! !   h = u1/(u1+u2)

! ! end function truncationfunction_h

! ! function truncationfunction_u(r_tilde) result(u)
! !   double precision,intent(in)  :: r_tilde
! !   double precision :: u

! !   if ((r_tilde<0.0d0).or.(r_tilde==0.0d0)) then
! !     u = 0.0d0
! !   else
! !     u = exp(-1.0d0/r_tilde)
! !   end if

! ! end function truncationfunction_u




! ! subroutine efem_basis_grad(xyz,location,Z,r0,t)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0,t
! !   double precision :: r,pi,f
! !   ! double precision,dimension(:),allocatable :: local_location

! !   pi=4.0d0*atan(1.0d0)

! !   call efem_psi_1s_grad(xyz,location,Z,r0,t)
! !   call truncationfunction_h_grad(xyz,location,r0,t)

! !   ! allocate(local_location(3))

! !   ! local_location = (/0.0d0,0.0d0,0.0d0/)
! !   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                               +(xyz(3)-location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)
! !   else
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)*truncationfunction_h(xyz,location,r0,t)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(1,1:3)
! !   end if


! !   ! local_location = (/1.0d0,0.0d0,0.0d0/)
! !   ! r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !   !                             +(xyz(3)-location(3)-local_location(3))**2)

! !   ! if (r<r0) then
! !   !   efem_phi_grad(2,1:3) = efem_1s_grad(2,1:3)
! !   ! else
! !   !   efem_phi_grad(2,1:3) = efem_1s_grad(2,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !   !                         +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(2,1:3)
! !   ! end if

! !   ! local_location = (/0.0d0,1.0d0,0.0d0/)
! !   ! r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !   !                             +(xyz(3)-location(3)-local_location(3))**2)

! !   ! if (r<r0) then
! !   !   efem_phi_grad(3,1:3) = efem_1s_grad(3,1:3)
! !   ! else
! !   !   efem_phi_grad(3,1:3) = efem_1s_grad(3,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !   !                         +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(3,1:3)
! !   ! end if

! !   ! local_location = (/0.0d0,0.0d0,1.0d0/)
! !   ! r = sqrt((xyz(1)-location(1)-local_location(1))**2+(xyz(2)-location(2)-local_location(2))**2&
! !   !                             +(xyz(3)-location(3)-local_location(3))**2)

! !   ! if (r<r0) then
! !   !   efem_phi_grad(4,1:3) = efem_1s_grad(4,1:3)
! !   ! else
! !   !   efem_phi_grad(4,1:3) = efem_1s_grad(4,1:3)*truncationfunction_h(xyz,location,local_location,r0,t)&
! !   !                         +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(4,1:3)
! !   ! end if



! ! end subroutine efem_basis_grad
















! !!!!!! Extended Finite Element function truncation function 

! ! !!!!!!!!!!! J.E.Pask paper 
! ! !!!!!!!!!!! https://www.sciencedirect.com/science/article/pii/S2352431616302048
! ! !!!!!!!!!!! https://ars.els-cdn.com/content/image/1-s2.0-S2352431616302048-mmc1.pdf

! ! subroutine efem_psi_1s_truncated(xyz,location,Z,r0)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0
! !   double precision :: r,pi,f

! !   pi=4.0d0*atan(1.0d0)

! !   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                               +(xyz(3)-location(3))**2)
! !   efem_phi(1) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,r0)

! ! end subroutine efem_psi_1s_truncated

! ! subroutine efem_basis_grad(xyz,location,Z,r0)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in) :: Z,r0
! !   double precision :: r,pi,f

! !   pi=4.0d0*atan(1.0d0)

! !   call efem_psi_1s_grad(xyz,location,Z,r0)
! !   call truncationfunction_h_grad(xyz,location,r0)

! !   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                               +(xyz(3)-location(3))**2)

! !   if (r<r0) then
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)
! !   else
! !     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)*truncationfunction_h(xyz,location,r0)&
! !                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(1,1:3)
! !   end if

! ! end subroutine efem_basis_grad

! ! subroutine efem_psi_1s_grad(xyz,location,Z,r0)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: Z,r0
! !   double precision :: r,pi,f

! !   pi=4.0d0*atan(1.0d0)

! !   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                               +(xyz(3)-location(3))**2)

! !   efem_1s_grad(1,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)-xyz(1))/r,&
! !                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)-xyz(2))/r,&
! !                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)-xyz(3))/r/)

! ! end subroutine efem_psi_1s_grad

! ! function truncationfunction_h(xyz,location,r0) result(h)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: r0
! !   double precision :: r,h

! !   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                               +(xyz(3)-location(3))**2)

! !   if ( r < r0 ) then
  
! !     h = 1.0d0+20.0d0*r**7.0d0/r0**7.0d0-70.0d0*r**6.0d0/r0**6.0d0+84.0d0*r**5.0d0/r0**5.0d0-35.0d0*r**4.0d0/r0**4.0d0

! !   else

! !     h = 0.0d0

! !   end if
  

! ! end function truncationfunction_h

! ! subroutine truncationfunction_h_grad(xyz,location,r0)
! !   double precision,dimension(:),intent(in) :: xyz,location
! !   double precision,intent(in)  :: r0
! !   double precision :: r,temp

! !     r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
! !                                 +(xyz(3)-location(3))**2)

! !     temp = 7.0d0*20.0d0*r**5.0d0/r0**7.0d0-6.0d0*70.0d0*r**4.0d0/r0**6.0d0&
! !           +5.0d0*84.0d0*r**3.0d0/r0**5.0d0-4.0d0*35.0d0*r**2.0d0/r0**4.0d0

! !     if ( r < r0 ) then 

! !       h_grad(1,1:3) = (/temp*(xyz(1)-location(1)),temp*(xyz(2)-location(2)),temp*(xyz(3)-location(3))/)

! !     else 

! !       h_grad(1,1:3) = (/0.0d0,0.0d0,0.0d0/)

! !     end if

! ! end subroutine truncationfunction_h_grad




! !!!!!!!!!!! Michigan paper 
! !!!!!!!!!!! https://journals.aps.org/prb/abstract/10.1103/PhysRevB.95.035112
! !!!!!!!!!!! https://journals.aps.org/prb/abstract/10.1103/PhysRevB.104.085112

! subroutine efem_psi_1s_truncated(xyz,location,Z,r0,t)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z,r0,t
!   double precision :: r,pi,f

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
!                               +(xyz(3)-location(3))**2)
!   efem_phi(1) = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*truncationfunction_h(xyz,location,r0,t)

! end subroutine efem_psi_1s_truncated

! subroutine efem_basis_grad(xyz,location,Z,r0,t)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in) :: Z,r0,t
!   double precision :: r,pi,f

!   pi=4.0d0*atan(1.0d0)

!   call efem_psi_1s_grad(xyz,location,Z)
!   call truncationfunction_h_grad(xyz,location,r0,t)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
!                               +(xyz(3)-location(3))**2)

!   if (r<r0) then
!     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)
!   else
!     efem_phi_grad(1,1:3) = efem_1s_grad(1,1:3)*truncationfunction_h(xyz,location,r0,t)&
!                           +1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*h_grad(1,1:3)
!   end if

! end subroutine efem_basis_grad

! subroutine efem_psi_1s_grad(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
!                               +(xyz(3)-location(3))**2)

!   efem_1s_grad(1,1:3)=(/Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(1)-xyz(1))/r,&
!                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(2)-xyz(2))/r,&
!                         Z*1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)*(location(3)-xyz(3))/r/)

! end subroutine efem_psi_1s_grad

! function truncationfunction_h(xyz,location,r0,t) result(h)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: r0,t
!   double precision :: r,r_tilde,h,u1,u2

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
!                               +(xyz(3)-location(3))**2)

!   r_tilde = 1.0d0-t*(r-r0)/r0

!   u1 = truncationfunction_u(r_tilde)
!   u2 = truncationfunction_u(1.0d0-r_tilde)

!   h = u1/(u1+u2)

! end function truncationfunction_h

! function truncationfunction_u(r_tilde) result(u)
!   double precision,intent(in)  :: r_tilde
!   double precision :: u

!   if ((r_tilde<0.0d0).or.(r_tilde==0.0d0)) then
!     u = 0.0d0
!   else
!     u = exp(-1.0d0/r_tilde)
!   end if

! end function truncationfunction_u

! subroutine truncationfunction_h_grad(xyz,location,r0,t)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: r0,t
!   double precision :: r,r_tilde,u1,u2

!     r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2&
!                                 +(xyz(3)-location(3))**2)

!     r_tilde = 1.0d0-t*(r-r0)/r0

!     u1 = truncationfunction_u(r_tilde)
!     u2 = truncationfunction_u(1.0d0-r_tilde)

!     h_grad(1,1:3) = (/u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
!                       *(location(1)-xyz(1))/r,&
!                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
!                       *(location(2)-xyz(2))/r,&
!                       u1*u2/(u1+u2)**2 * (2.0d0*r_tilde**2-2.0d0*r_tilde+1.0d0)/(r_tilde*(1.0d0-r_tilde))**2*(-t/r0)&
!                       *(location(3)-xyz(3))/r/)

! end subroutine truncationfunction_h_grad








! subroutine psi_1s(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   psi_square_100 = 1.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*exp(-Z*r)

! end subroutine psi_1s

! subroutine psi_2s(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   psi_square_200 = 1.0d0/sqrt(32.0d0*pi)*Z**(3.0d0/2.0d0)*(2.0d0-Z*r)*exp(-Z*r/2.0d0)

! end subroutine psi_2s

! subroutine psi_2x(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: sin_theta,cos_phi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       sin_theta = 1.0d0
!       cos_phi = 1.0d0
!   else
!       sin_theta = sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)/r
!       cos_phi = (location(1)-xyz(1))/sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)
!   end if

!   if (sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)-0.0d0<1E-8) cos_phi = 0.0d0
      

!   psi_square_21x = 1.0d0/sqrt(32.0d0*pi)*Z**(3.0d0/2.0d0)*(Z*r)*exp(-Z*r/2.0d0)*sin_theta*cos_phi

! end subroutine psi_2x

! subroutine psi_2y(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: sin_theta,sin_phi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       sin_theta = 1.0d0
!       sin_phi = 1.0d0
!   else
!       sin_theta = sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)/r
!       sin_phi = (location(2)-xyz(2))/sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)
!   end if

!   if (sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)-0.0d0<1E-8) sin_phi = 0.0d0

!   psi_square_21y = 1.0d0/sqrt(32.0d0*pi)*Z**(3.0d0/2.0d0)*(Z*r)*exp(-Z*r/2.0d0)*sin_theta*sin_phi

! end subroutine psi_2y

! subroutine psi_2z(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: cos_theta

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       cos_theta = 1.0d0
!   else
!       cos_theta = (location(3)-xyz(3))/r
!   end if

!   psi_square_21z = 1.0d0/sqrt(32.0d0*pi)*Z**(3.0d0/2.0d0)*(Z*r)*exp(-Z*r/2.0d0)*cos_theta

! end subroutine psi_2z


! subroutine psi_3s(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   psi_square_300 = 1.0d0/(81.0d0*sqrt(3.0d0*pi))*Z**(3.0d0/2.0d0)*(27.0d0-18.0d0*(Z*r)+2.0d0*(Z*r)**2)*exp(-Z*r/3.0d0)

! end subroutine psi_3s

! subroutine psi_3x(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: sin_theta,cos_phi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       sin_theta = 1.0d0
!       cos_phi = 1.0d0
!   else
!       sin_theta = sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)/r
!       cos_phi = (location(1)-xyz(1))/sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)
!   end if

!   if (sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)-0.0d0<1E-8) cos_phi = 0.0d0
      

!   psi_square_31x = 1.0d0/81.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*(6.0d0-Z*r)*(Z*r)*exp(-Z*r/3.0d0)*sin_theta*cos_phi

! end subroutine psi_3x

! subroutine psi_3y(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: sin_theta,sin_phi

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       sin_theta = 1.0d0
!       sin_phi = 1.0d0
!   else
!       sin_theta = sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)/r
!       sin_phi = (location(2)-xyz(2))/sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)
!   end if

!   if (sqrt((location(1)-xyz(1))**2+(location(2)-xyz(2))**2)-0.0d0<1E-8) sin_phi = 0.0d0

!   psi_square_31y = 1.0d0/81.0d0/sqrt(pi)*Z**(3.0d0/2.0d0)*(6.0d0-Z*r)*(Z*r)*exp(-Z*r/3.0d0)*sin_theta*sin_phi

! end subroutine psi_3y

! subroutine psi_3z(xyz,location,Z)
!   double precision,dimension(:),intent(in) :: xyz,location
!   double precision,intent(in)  :: Z
!   double precision :: r,pi
!   double precision :: cos_theta

!   pi=4.0d0*atan(1.0d0)

!   r = sqrt((xyz(1)-location(1))**2+(xyz(2)-location(2))**2+(xyz(3)-location(3))**2)

!   if (r-0.0d0<1E-8) then
!       cos_theta = 1.0d0
!   else
!       cos_theta = (location(3)-xyz(3))/r
!   end if

!   psi_square_31z = 1.0d0/81.0d0*sqrt(2.0d0/pi)*Z**(3.0d0/2.0d0)*(6.0d0-Z*r)*(Z*r)*exp(-Z*r/3.0d0)*cos_theta

! end subroutine psi_3z


! function distance(location1,location2) result(d0)
    
!     double precision,dimension(:),intent(in) :: location1,location2
!     double precision :: d0

!     d0=sqrt((location1(1)-location2(1))**2+(location1(2)-location2(2))**2+(location1(3)-location2(3))**2)

! end function distance


! subroutine build_quaternionmatrix(Nn)
!   integer, intent(in) :: Nn
!   integer :: i,l

!   do i=1,Nn
!       do l=IA(i),IA(i+1)-1
!           call quaternion((i-1)*4+1)%insert((JA(l)-1)*4+1)
!           call quaternion((i-1)*4+1)%insert((JA(l)-1)*4+2)
!           call quaternion((i-1)*4+1)%insert((JA(l)-1)*4+3)
!           call quaternion((i-1)*4+1)%insert((JA(l)-1)*4+4)

!           call quaternion((i-1)*4+2)%insert((JA(l)-1)*4+1)
!           call quaternion((i-1)*4+2)%insert((JA(l)-1)*4+2)
!           call quaternion((i-1)*4+2)%insert((JA(l)-1)*4+3)
!           call quaternion((i-1)*4+2)%insert((JA(l)-1)*4+4)

!           call quaternion((i-1)*4+3)%insert((JA(l)-1)*4+1)
!           call quaternion((i-1)*4+3)%insert((JA(l)-1)*4+2)
!           call quaternion((i-1)*4+3)%insert((JA(l)-1)*4+3)
!           call quaternion((i-1)*4+3)%insert((JA(l)-1)*4+4)
          
!           call quaternion((i-1)*4+4)%insert((JA(l)-1)*4+1)
!           call quaternion((i-1)*4+4)%insert((JA(l)-1)*4+2)
!           call quaternion((i-1)*4+4)%insert((JA(l)-1)*4+3)
!           call quaternion((i-1)*4+4)%insert((JA(l)-1)*4+4)
!       enddo
!   enddo

! end subroutine build_quaternionmatrix



! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! subroutine HartreeFock_DIIS(it,Nn,Nstates,psi_i,psi_g,psi_previous,error_previous,S,IA,JA)
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!   ! it             (input)         integer :: the current number of SCF cycle (should be starting from ZERO)
!   ! Nn             (input)         integer :: the dimension of wavefunctions
!   ! Nstates        (input)         integer :: number of occupied states
!   ! psi_i          (input)         double precision (Nn,:) :: the input wavefunctions of current SCF cycle
!   ! psi_g          (input/output)  double precision (Nn,:) :: the computed wavefunctions of current SCF cycle
!   ! psi_previous   (input/output)  double precision (Nn,:,:) :: a 3D matrix that stores all the previous wavefunctions 
!   ! error_previous (input/output)  double precision (Nn,:,:) :: a 3D matrix that stores all the previous wavefunctions error
!   ! S              (input)         double precision (:) :: the non-zero elements of FEM S mass matrix in CSR format
!   ! IA             (input)         integer (:) :: the ROW_index of FEM S mass matrix in CSR format
!   ! JA             (input)         integer (:) :: the COL_index of FEM S mass matrix in CSR format

!   implicit none
!   !-------------------------------------
!   integer,intent(in) :: it,Nn,Nstates
!   double precision,dimension(:,:),intent(in) :: psi_i
!   double precision,dimension(:,:),intent(inout) :: psi_g
!   double precision,dimension(:,:,:),intent(inout) :: psi_previous,error_previous
!   double precision,dimension(:),intent(in) :: S
!   integer,dimension(:),intent(in) :: IA,JA

!   double precision,dimension(:,:),allocatable :: B
!   double precision,dimension(:),allocatable :: f,temp
!   integer,allocatable :: i,ii,k

!   integer,dimension(:),allocatable:: ipiv
!   double precision,dimension(:),allocatable :: work
!   integer,allocatable :: info

!   allocate(i)

!   do i=1,Nstates
!     psi_previous(:,i,it+1)=psi_i(:,i)
!   enddo

!   do i=1,Nstates
!     ! if (psi_g(1,i)*psi_i(1,i)<0) psi_g(:,i)=-psi_g(:,i)
!     if (dot_product(psi_g(:,i),psi_i(:,i))<0.0d0) psi_g(:,i)=-psi_g(:,i)
!     error_previous(:,i,it+1)=psi_g(:,i)-psi_i(:,i)
!   enddo


!   ! if (it>2) then  ! DIIS starts from it=3

!   !     ! print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
!   !     print *,"use DIIS(Pulay mixing) to extrapolate the solution"
!   !     print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'

!   !     allocate(ii)
!   !     allocate(k)
!   !     allocate(B(4,4))
!   !     allocate(f(4))
!   !     allocate(temp(Nn))

!   !     B(:,:)=0.0d0
!   !     ! only take three previous error to construct the matrix B(1:3,1:3)
!   !     do i=it+1-2,it+1
!   !         do ii=it+1-2,it+1
!   !             do k=1,Nstates
!   !             call mkl_dcsrgemv('N', Nn, S, IA, JA, error_previous(:,k,ii), temp)
!   !             B(i-it+2,ii-it+2)=B(i-it+2,ii-it+2)+dot_product(error_previous(:,k,i),temp)
!   !             enddo
!   !         end do
!   !     enddo

!   !     f(:)=0.0d0
!   !     B(:,4)=1.0d0
!   !     B(4,:)=1.0d0
!   !     B(4,4)=0.0d0
!   !     f(4)=1.0d0

!   !     allocate(work(4))
!   !     allocate(ipiv(4))
!   !     allocate(info)

!   !     ! solve the linear system
!   !     call DSYSV('L',4,1,B(1:4,1:4),4,ipiv,f(1:4),4,work,4,info)

!   !     ! update the next psi to the occupied states
!   !     psi_g(1:Nn,:)=0.0d0
!   !     do k=1,Nstates
!   !         do i=it+1-2,it+1
!   !             temp(:)=psi_previous(:,k,i)+error_previous(:,k,i)
!   !             psi_g(:,k)=psi_g(:,k)+f(i-it+2)*temp(:)
!   !         enddo
!   !     enddo

!   !     deallocate(ii)
!   !     deallocate(k)
!   !     deallocate(B)
!   !     deallocate(f)
!   !     deallocate(temp)
!   !     deallocate(work)
!   !     deallocate(ipiv)
!   !     deallocate(info)

!   ! end if


!   ! print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
!   print *,"use DIIS(Pulay mixing) to extrapolate the solution"
!   print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'

!   allocate(ii)
!   allocate(k)
!   allocate(B(it+2,it+2))
!   allocate(f(it+2))
!   allocate(temp(Nn))

!   B(:,:)=0.0d0
!   ! only take three previous error to construct the matrix B(1:3,1:3)
!   ! do i=it+1-2,it+1
!   !     do ii=it+1-2,it+1
!   !         do k=1,Nstates
!   !         call mkl_dcsrgemv('N', Nn, S, IA, JA, error_previous(:,k,ii), temp)
!   !         B(i-it+2,ii-it+2)=B(i-it+2,ii-it+2)+dot_product(error_previous(:,k,i),temp)
!   !         enddo
!   !     end do
!   ! enddo
!   do i=1,it+1
!     do ii=1,it+1
!         do k=1,Nstates
!           call mkl_dcsrgemv('N', Nn, S, IA, JA, error_previous(:,k,ii), temp)
!           B(i,ii)=B(i,ii)+dot_product(error_previous(:,k,i),temp)
!         enddo
!     end do
!   enddo

!   f(:)=0.0d0
!   B(:,it+2)=1.0d0
!   B(it+2,:)=1.0d0
!   B(it+2,it+2)=0.0d0
!   f(it+2)=1.0d0

!   allocate(work(it+2))
!   allocate(ipiv(it+2))
!   allocate(info)

!   ! solve the linear system
!   call DSYSV('L',it+2,1,B(1:it+2,1:it+2),it+2,ipiv,f(1:it+2),it+2,work,it+2,info)

!   ! update the next psi to the occupied states
!   psi_g(1:Nn,:)=0.0d0
!   do k=1,Nstates
!       do i=1,it+1
!           temp(:)=psi_previous(:,k,i)+error_previous(:,k,i)
!           psi_g(:,k)=psi_g(:,k)+f(i)*temp(:)
!       enddo
!   enddo

!   deallocate(ii)
!   deallocate(k)
!   deallocate(B)
!   deallocate(f)
!   deallocate(temp)
!   deallocate(work)
!   deallocate(ipiv)
!   deallocate(info)


!   deallocate(i)


! end subroutine HartreeFock_DIIS



! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! subroutine KohnSham_DIIS(it,Nn,Nstates,ni_g,nq_g,n_previous,error_previous,S,IA,JA,alpha)
!   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     ! it             (input)         integer :: the current number of SCF cycle (should be starting from ZERO)
!     ! Nn             (input)         integer :: the dimension of wavefunctions
!     ! Nstates        (input)         integer :: number of occupied states
!     ! psi_i          (input)         double precision (Nn,:) :: the input wavefunctions of current SCF cycle
!     ! psi_g          (input/output)  double precision (Nn,:) :: the computed wavefunctions of current SCF cycle
!     ! psi_previous   (input/output)  double precision (Nn,:) :: a 3D matrix that stores all the previous wavefunctions 
!     ! error_previous (input/output)  double precision (Nn,:) :: a 3D matrix that stores all the previous wavefunctions error
!     ! S              (input)         double precision (:) :: the non-zero elements of FEM S mass matrix in CSR format
!     ! IA             (input)         integer (:) :: the ROW_index of FEM S mass matrix in CSR format
!     ! JA             (input)         integer (:) :: the COL_index of FEM S mass matrix in CSR format
  
!     implicit none
!     !-------------------------------------
!     integer,intent(in) :: it,Nn,Nstates
!     double precision,dimension(:),intent(in) :: ni_g
!     double precision,dimension(:),intent(inout) :: nq_g
!     double precision,dimension(:,:),intent(inout) :: n_previous,error_previous
!     double precision,dimension(:),intent(in) :: S
!     integer,dimension(:),intent(in) :: IA,JA
!     double precision,intent(in) :: alpha
  
!     double precision,dimension(:,:),allocatable :: B
!     double precision,dimension(:),allocatable :: f,temp
!     integer,allocatable :: i,ii
  
!     integer,dimension(:),allocatable:: ipiv
!     double precision,dimension(:),allocatable :: work
!     integer,allocatable :: info


!     print *,"use DIIS(Pulay mixing) to extrapolate the solution"
!     print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
  
!     if (it==0) then
!         n_previous(it+1,:)=ni_g
!         error_previous(it+1,:)=nq_g-ni_g
!     else
!         allocate(i)
!         allocate(ii)
!         allocate(B(it+2,it+2))
!         allocate(f(it+2))
!         allocate(temp(Nn))

!         !! build subspace
!         n_previous(it+1,:)=ni_g
!         error_previous(it+1,:)=nq_g-ni_g

!         do i=1,it+1
!             do ii=1,it+1
!                 ! call mkl_dcsrgemv('N',Nn,S,IA,JA,error_previous(i,:),temp)
!                 ! B(i,ii)=dot_product(temp,error_previous(ii,:))
!                 B(i,ii)=dot_product(error_previous(i,:)*volumegweight,error_previous(ii,:)) 
!             end do
!         enddo
!         B(:,it+2)=1.0d0
!         B(it+2,:)=1.0d0
!         B(it+2,it+2)=0.0d0
!         f(:)=0.0d0
!         f(it+2)=1.0d0
!         allocate(work(it+2))
!         allocate(ipiv(it+2))
!         allocate(info)
!         !! solve linear system Bx=f   
!         call  DSYSV('L',it+2,1,B(1:it+2,1:it+2),it+2,ipiv(1:it+2),f(1:it+2),it+2,work(1:it+2),it+2,info)
!         nq_g=0.0d0
!         do i=1,it+1
!             nq_g=nq_g+f(i)*(n_previous(i,:)+error_previous(i,:))
!         enddo
!         do i=1,size(nq_g)
!             if (nq_g(i)<0.0d0) then
!                 nq_g(i) = 0.0d0
!             end if
!         enddo
!         deallocate(i)
!         deallocate(ii)
!         deallocate(B)
!         deallocate(f)
!         deallocate(temp)
!         deallocate(work)
!         deallocate(ipiv)
!         deallocate(info)
!     end if


!     ! if (it==0) then
!     !     nq=nq-alpha*ri
!     ! else
!     !     ! build subspace
!     !     dN(itm,:)=ni-ni_old
!     !     dR(itm,:)=ri-ri_old

!     !     do i=1,itm
!     !         do ii=1,itm
!     !             call mkl_dcsrgemv('N',Nn,B,IA,JA,dR(ii,:),temp1)
!     !             B00(i,ii)=dot_product(temp1,dR(i,:)) 
!     !         end do
!     !         call mkl_dcsrgemv('N',Nn,B,IA,JA,ri,temp1)
!     !         f(i)=dot_product(dR(i,:),temp1)
!     !     enddo
!     !     !! solve linear system Bx=f   
!     !     call  DSYSV('L',itm,1, B00, M9, IPIV, f, M9, WORK,M9, info_scf )
!     !     nq=0.0d0
!     !     do i=1,itm
!     !         nq=nq+f(i)*(dN(i,:)+alpha*dR(i,:))
!     !     enddo
!     !     nq=ni+alpha*ri-alpha0*nq
!     !     do i=1,Nn
!     !         if (nq(i)<0.0d0) then
!     !             nq(i) = 0.0d0
!     !         end if
!     !     enddo
!     ! end if
  
  
!   end subroutine KohnSham_DIIS







!   subroutine set_mesh_1(name,offset)
!     character(len=*), intent(in) :: name
!     double precision,intent(in) :: offset
!     double precision,dimension(:,:),allocatable :: dedge,rbox
!     integer,allocatable :: Nmuffin,Nmuffin_total,Nface,Nface_total
!     integer,allocatable :: i,k,ii,l
!     double precision,dimension(:,:),allocatable :: point_muffin
!     integer,dimension(:,:),allocatable :: face_muffin
!     integer, allocatable :: dummy
!     character(len=:), allocatable :: line,charI
!     integer,allocatable :: nbbranch2
!     double precision,dimension(:,:),allocatable :: typeII

!     integer :: len=400,stat,error
!     character(len=400) :: dir!,dir_muffins

!     integer :: rank

!     call get_environment_variable('QUASARROOT',dir,len,stat) 
!     if (stat /= 0) then
!        print *,'QUASARROOT environment variable must be defined first!'
!       !  call MPI_Abort(MPI_COMM_WORLD,error)
!     end if

!     allocate(Nmuffin,Nmuffin_total,Nface,Nface_total,dummy,i,k,ii,l)
!     allocate(character(len=10) :: charI)

!     ! then
!     ! #ifdef MPI
!     if (rank==0) then
!     print *," -------------------------------------------"
!     print *,"|                 set Mesh                 |" !!!!! node number is ZERO-base for TETGEN, but ONE-base for DFT code
!     print *," -------------------------------------------"
!     end if
!     ! #endif


!     ! !!! Type (I) generic 3D coordinates of muffin surface with radius 1.0d0
!     ! call typeI_muffin(nbbranch1,typeI)

!     ! !!! Type (II) generic 3D coordinates of muffin inside interstitial with radius 1.0d0+epsilon
!     ! allocate(nbbranch2)
!     ! call typeII_muffin(nbbranch2,typeII)




!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     !!!!! CREATE .poly MESH (easy way-- Could be periodic) !!!!!!!!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     !! legacy option
!     allocate(dedge(2,3)) !distance to edges - dedge(1,:) is left(negative); dedge(2,:) is right(positive)
!     ! offset=offset0
!     dedge=offset

!     ! 8 points of the real box (computational domain)
!     allocate(rbox(8,3))

!     rbox(1,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(1,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(1,3)=minval(at(:)%c(3))-dedge(1,3)


!     rbox(2,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(2,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(2,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(3,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(3,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(3,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(4,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(4,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(4,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(5,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(5,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(5,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(6,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(6,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(6,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(7,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(7,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(7,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(8,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(8,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(8,3)=maxval(at(:)%c(3))+dedge(2,3)


!     Nmuffin_total=0
!     do k=1,nbat
!       i=at(k)%core
!       write(charI,"(I5)"), i
!       ! open(10,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!       open(10,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!       read(10,*) Nmuffin
!       close(10)
!       Nmuffin_total=Nmuffin_total+Nmuffin
!     enddo

!     ! Nmuffin_total=Nmuffin_total+nbbranch2*nbat

!     Nface_total=0
!     do k=1,nbat
!         i=at(k)%core
!         write(charI,"(I5)"), i
!         ! open(10,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         open(10,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         read(10,*) Nface
!         close(10)
!         Nface_total=Nface_total+Nface
!     enddo

!     ! Nmuffin_total=Nmuffin_total+26*nbat !!! number of faces in rhombicuboctahedron (26) * number of atoms





!     open(10,file=trim(name)//'.poly',status='replace')
!     !!!!!!!!!!!!!!!!!!!!
!     !!!!!!!! NODES
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') "# Part 1 - node list"
!     write(10,'(A)') "# node count,[dim], [attribute], [boundary marker]"

    

!      write(10,*) 8+Nmuffin_total,3,0,1
!     ! write(10,*) 8+Nmuffin_total+nbbranch2*nbat,3,0,1
!     !! box 3d
!     20 FORMAT(I0,X,3(XF10.6),2X,I0)
!     do i=1,8
!         write(10,20) i-1,rbox(i,:),0
!     enddo

!     Nmuffin_total=0
    
!     !! atoms muffin surface
!     do k=1,nbat
!         ! radius is average between calculated- empirical atomic radius
!         ! radius muffin is 3/4 of that
!         r=(PTABLE(at(k)%core)%rcalc+PTABLE(at(k)%core)%remp)/2.0d0 
!         ! if (p==1) r=PTABLE(p)%remp !! special cae H atom (too close from other atom.. ex SiH4 overlap)
!         ro=r*(3.0d0/4.0d0)

!         i=at(k)%core
!         write(charI,"(I5)"), i
!         ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         read(12,*) Nmuffin  
!         allocate(point_muffin(1:Nmuffin,1:3))
!         do ii=1,Nmuffin
!         read(12,*) dummy,point_muffin(ii,1),point_muffin(ii,2),point_muffin(ii,3)
!         enddo
!         close(12)
        

!         ro=1.0d0!0.5d0!1.0d0!1.5d0*ro!0.75d0!1.0d0!0.85d0!1.0d0

!         do i=1,Nmuffin
!             !!! according to atom number place different radius of muffin
!             write(10,20) 8+Nmuffin_total+i-1,point_muffin(i,:)*ro+at(k)%c(:),10+k 
!         end do

!         Nmuffin_total=Nmuffin_total+Nmuffin

!         deallocate(point_muffin)

!     end do
!     ! !!! interstitial interior muffin layer
!     ! do k=1,nbat
!     !   ! radius is average between calculated- empirical atomic radius
!     !   ! radius muffin is 3/4 of that
!     !   r=(PTABLE(at(k)%core)%rcalc+PTABLE(at(k)%core)%remp)/2.0d0
!     !   !ro=r*(25.0d0/28.0d0) !(3.0d0/4.0d0+1.0d0/7.0d0)
!     !   ro=r*(3.0d0/4.0d0+1.0d0/6.0d0)
!     !   !ro=r*(5.0d0/6.0d0) !r*(2.0d0/3.0d0+1.0d0/6.0d0)

!     !   !ro=r*(2.0d0/3.0d0+1.0d0/8.0d0)
!     !   do i=1,nbbranch2
!     !   !if (i/=nbbranch2) then
!     !     write(10,20) 8+Nmuffin_total+nbbranch2*(k-1)+i-1,typeII(i,:)*ro+at(k)%c(:),0
!     !   !   else
!     !   !   write(10,20) 8+nbbranch1*nbat+nbbranch2*(k-1)+i,typeII(i,1)*r+at(k)%c(1),typeII(i,2)*r+at(k)%c(2),typeII(i,3)*r*1.00d0+at(k)%c(3),0
!     !   !   endif
!     ! end do
!     ! end do

  


!     ! print *,Nmuffin_total

!     ! stop

!     ! !!! interstitial interior muffin layer
!     ! do k=1,nbat
!     !     ! radius is average between calculated- empirical atomic radius
!     !     ! radius muffin is 3/4 of that
!     !     r=(PTABLE(at(k)%core)%rcalc+PTABLE(at(k)%core)%remp)/2.0d0
!     !     !ro=r*(25.0d0/28.0d0) !(3.0d0/4.0d0+1.0d0/7.0d0)
!     !     ro=r*(3.0d0/4.0d0+1.0d0/6.0d0)
!     !     !ro=r*(5.0d0/6.0d0) !r*(2.0d0/3.0d0+1.0d0/6.0d0)

!     !     ! ro=r*(2.0d0/3.0d0+1.0d0/8.0d0)
!     !     ! ro=1.0d0!+1.0d0/6.0d0
!     !     do i=1,nbbranch2
!     ! !if (i/=nbbranch2) then
!     !     write(10,20) 8+Nmuffin_total+i-1,typeII(i,:)*ro+at(k)%c(:),0
!     !     !   else
!     !     !   write(10,20) 8+nbbranch1*nbat+nbbranch2*(k-1)+i,typeII(i,1)*r+at(k)%c(1),typeII(i,2)*r+at(k)%c(2),typeII(i,3)*r*1.00d0+at(k)%c(3),0
!     !     !   endif
!     ! end do
!     ! end do





!     ! stop



!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
!     !!!!!!!!!!!!!! FACES 
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') ""
!     write(10,'(A)') "# Part 2 - facet list"
!     write(10,'(A)') "# facet count, [boundary marker]"



!     ! write(10,*) 6+Nface*Nbat,1
!     write(10,*) 6+Nface_total,1
!     ! write(10,*) Nface_total,1

!     write(10,'(A)') "#list all facets one by one<<<<<<<<"
!     write(10,'(A)') "#First line: <# of polygons> [# of holes] [boundary marker]"
!     write(10,'(A)') "#Following lines list # of polygons:"
!     write(10,'(A)') "#<# of corners> <corner 1> <corner 2> ... <corner #>"
!     write(10,'(A)') "#..."
!     write(10,'(A)') "#Following lines list # of holes (if any):"
!     write(10,'(A)') "#<hole #> <x> <y> <z>"

!     ! Domain box 6 faces
!     write(10,*) 1,0,1
!     write(10,*) 4,0,1,5,4 !1,2,6,5 
!     write(10,*) 1,0,1
!     write(10,*) 4,0,1,2,3 !1,2,3,4 
!     write(10,*) 1,0,1
!     write(10,*) 4,4,5,6,7 !5,6,7,8 
!     write(10,*) 1,0,1
!     write(10,*) 4,2,3,7,6 !3,4,8,7 
!     write(10,*) 1,0,1
!     write(10,*) 4,0,3,7,4 !1,4,8,5 
!     write(10,*) 1,0,1
!     write(10,*) 4,1,2,6,5 !2,3,7,6

!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,1,5,4 !1,2,6,5 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,1,2,3 !1,2,3,4 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,4,5,6,7 !5,6,7,8 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,2,3,7,6 !3,4,8,7 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,3,7,4 !1,4,8,5 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,1,2,6,5 !2,3,7,6

!     Nmuffin_total=0

!     do i=1,Nbat

!         l=at(i)%core
!         write(charI,"(I5)"), l
!         ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         read(12,*) Nmuffin
!         close(12)
!         Nmuffin_total=Nmuffin_total+Nmuffin

!         k=at(i)%core
!         write(charI,"(I5)"), k
!         ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         read(12,*) Nface
!         allocate(face_muffin(1:Nface,1:3))
!         do ii=1,Nface
!         read(12,*) dummy,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)

!         write(10,*) 1, 0, 1
!         write(10,*) 3,face_muffin(ii,1)+8+Nmuffin_total-Nmuffin&
!                      ,face_muffin(ii,2)+8+Nmuffin_total-Nmuffin&
!                      ,face_muffin(ii,3)+8+Nmuffin_total-Nmuffin
        
!         enddo
!         close(12)

!         deallocate(face_muffin)

!     enddo



!     !!!!!!!!!!!!!!!!!!!!
!     !!!! Holes !!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') 
!     write(10,'(A)') "# Part 3 - onle hole count"
!     write(10,'(A)') "#Following lines list # of holes:"
!     write(10,'(A)') "#<hole #> <x> <y> <z>"
!     ! write(10,*) nbat
!     ! do i=1,nbat
!     ! write(10,'(I0,X,3(XF10.6))') i, at(i)%c(:)
!     ! enddo
!     write(10,*) 0


!     !!!!!!!!!!!!!!!!!!!!
!     !!!! Region !!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') 
!     write(10,'(A)') "# Part 4 - one line region count"
!     write(10,'(A)') "#Following lines list # of region attributes:"
!     write(10,'(A)') "#<region #> <x> <y> <z> <region number> <region attribute>"
!     write(10,*) 0

!     close(10)






!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     !!!!!!!!!  tetgen  !!!!!!!!!!!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     allocate(character(len=50) :: line)

!     !! q refine  - h for help
!     !! V for statistics !! k is vtk 
!     line='tetgen -pq'//trim(qtetgen)//'efkV '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'efkVY '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'efkVYm '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'ef '//trim(name)//'.poly'  
!     print *,line
!     call execute_command_line(line)

!     deallocate(line,charI)
!     deallocate(Nmuffin,Nmuffin_total,Nface,Nface_total,dummy,i,k,ii,l)
!     deallocate(dedge,rbox)
!     ! deallocate(nbbranch2)
!     ! deallocate(typeII)

!   end subroutine set_mesh_1



!   subroutine set_mesh_2(name,name_unitcell,offset,iii)
!     character(len=*), intent(in) :: name,name_unitcell
!     double precision,intent(in) :: offset
!     integer :: iii
!     double precision,dimension(:,:),allocatable :: dedge,rbox
!     integer,allocatable :: Nmuffin,Nmuffin_total,Nface,Nface_total
!     integer,allocatable :: i,k,ii,l
!     double precision,dimension(:,:),allocatable :: point_muffin
!     integer,dimension(:,:),allocatable :: face_muffin
!     integer, allocatable :: dummy
!     character(len=:), allocatable :: line,charI
!     integer,allocatable :: nbbranch2
!     double precision,dimension(:,:),allocatable :: typeII

!     double precision,allocatable :: box_x,box_y,box_z
!     ! integer,allocatable :: iii

!     integer,dimension(:,:),allocatable :: ele
!     integer :: Ne

!     integer :: len=400,stat,error
!     character(len=400) :: dir!,dir_muffins

!     call get_environment_variable('QUASARROOT',dir,len,stat) 
!     if (stat /= 0) then
!        print *,'QUASARROOT environment variable must be defined first!'
!       !  call MPI_Abort(MPI_COMM_WORLD,error)
!     end if

!     allocate(Nmuffin,Nmuffin_total,Nface,Nface_total,dummy,i,k,ii,l)
!     allocate(character(len=10) :: charI)

!     allocate(box_x,box_y,box_z)
!     ! allocate(iii)

!     ! then

!     print *," -------------------------------------------"
!     print *,"|                 set Mesh                 |" !!!!! node number is ZERO-base for TETGEN, but ONE-base for DFT code
!     print *," -------------------------------------------"



!     ! !!! Type (II) generic 3D coordinates of muffin inside interstitial with radius 1.0d0+epsilon
!     ! allocate(nbbranch2)
!     ! call typeII_muffin(nbbranch2,typeII)


!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     !!!!! CREATE .poly MESH (easy way-- Could be periodic) !!!!!!!!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     !! legacy option
!     allocate(dedge(2,3)) !distance to edges - dedge(1,:) is left(negative); dedge(2,:) is right(positive)
!     ! offset=offset0
!     dedge=offset

!     ! 8 points of the real box (computational domain)
!     allocate(rbox(8,3))

!     rbox(1,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(1,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(1,3)=minval(at(:)%c(3))-dedge(1,3)


!     rbox(2,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(2,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(2,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(3,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(3,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(3,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(4,1)=minval(at(:)%c(1))-dedge(1,1)
!     rbox(4,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(4,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(5,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(5,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(5,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(6,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(6,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(6,3)=minval(at(:)%c(3))-dedge(1,3)

!     rbox(7,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(7,2)=maxval(at(:)%c(2))+dedge(2,2)
!     rbox(7,3)=maxval(at(:)%c(3))+dedge(2,3)

!     rbox(8,1)=maxval(at(:)%c(1))+dedge(2,1)
!     rbox(8,2)=minval(at(:)%c(2))-dedge(1,2)
!     rbox(8,3)=maxval(at(:)%c(3))+dedge(2,3)

!     box_x=rbox(5,1)-rbox(1,1)
!     box_y=rbox(2,2)-rbox(1,2)
!     box_z=rbox(4,3)-rbox(1,3)

!     iii=iii+1

!     Nmuffin_total=0
!     ! do k=1,nbat
!     do k=iii,nbat
!       i=at(k)%core
!       write(charI,"(I5)"), i
!       ! open(10,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!       open(10,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!       read(10,*) Nmuffin
!       close(10)
!       Nmuffin_total=Nmuffin_total+Nmuffin
!     enddo

!     ! Nmuffin_total=Nmuffin_total+nbbranch2*nbat

!     Nface_total=0
!     ! do k=1,nbat
!     do k=iii,nbat
!         i=at(k)%core
!         write(charI,"(I5)"), i
!         ! open(10,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         open(10,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         read(10,*) Nface
!         close(10)
!         Nface_total=Nface_total+Nface
!     enddo



!     !!!! read 6 box faces' node and face files
!     ! do i=1,6
!       ! write(charI,"(I5)"), i
!       ! open(10,file='../../database_muffins/box.node',status='old')
!       open(10,file=trim(dir)//'/database_muffins/box.node',status='old')
!       read(10,*) Nmuffin
!       close(10)
!       Nmuffin_total=Nmuffin_total+Nmuffin
!     ! enddo

!     ! do i=1,6
!       ! write(charI,"(I5)"), i
!       ! open(10,file='../../database_muffins/box.face',status='old')
!       open(10,file=trim(dir)//'/database_muffins/box.face',status='old')
!       read(10,*) Nface
!       close(10)
!       Nface_total=Nface_total+Nface
!     ! enddo


!     ! print *,Nmuffin_total

    
!     ! open(12,file='trans-polyacetylene_unitcell.1_new.ele',status='replace')

!     !   open(10,file='trans-polyacetylene_unitcell.1.ele',status='old')
!     !   read(10,*) Ne
!     !   write(12,'(1I7)') Ne
!     !   allocate(ele(Ne,4))
!     !   do ii=1,Ne
!     !     read(10,*) dummy,ele(ii,1),ele(ii,2),ele(ii,3),ele(ii,4)
!     !     write(12,'(5I7)') dummy,ele(ii,1)+Nmuffin_total,ele(ii,2)+Nmuffin_total,ele(ii,3)+Nmuffin_total,ele(ii,4)+Nmuffin_total
!     !   enddo
!     !   close(10)
    
!     ! close(12)


!     ! open(12,file='trans-polyacetylene_unitcell.1_new.edge',status='replace')

!     !   open(10,file='trans-polyacetylene_unitcell.1.edge',status='old')
!     !   read(10,*) Ne
!     !   write(12,'(1I7)') Ne
!     !   deallocate(ele)
!     !   allocate(ele(Ne,2))
!     !   do ii=1,Ne
!     !     read(10,*) dummy,ele(ii,1),ele(ii,2)
!     !     write(12,'(5I7)') dummy,ele(ii,1)+Nmuffin_total,ele(ii,2)+Nmuffin_total
!     !   enddo
!     !   close(10)
    
!     ! close(12)





!     ! open(10,file='graphene_primitive_itat.1.node',status='old')
!     ! open(10,file='trans-polyacetylene.1_new.node',status='old')
!     ! open(10,file='trans-polyacetylene_unitcell.1.node',status='old')
!       open(10,file=trim(name_unitcell)//'.node',status='old')
!     read(10,*) Nmuffin
!     close(10)
!     Nmuffin_total=Nmuffin_total+Nmuffin

!     ! open(10,file='graphene_primitive_itat.1.face',status='old')
!     ! open(10,file='trans-polyacetylene.1_new.face',status='old')
!     ! open(10,file='trans-polyacetylene_unitcell.1.face',status='old')
!     open(10,file=trim(name_unitcell)//'.face',status='old')
!     read(10,*) Nface
!     close(10)
!     Nface_total=Nface_total+Nface







!     ! Nmuffin_total=Nmuffin_total+26*nbat !!! number of faces in rhombicuboctahedron (26) * number of atoms





!     open(10,file=trim(name)//'.poly',status='replace')
!     !!!!!!!!!!!!!!!!!!!!
!     !!!!!!!! NODES
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') "# Part 1 - node list"
!     write(10,'(A)') "# node count,[dim], [attribute], [boundary marker]"

    

!     !  write(10,*) 8+Nmuffin*nbat,3,0,1
!     ! write(10,*) 8+Nmuffin_total,3,0,1
!     write(10,*) Nmuffin_total,3,0,1
!     !! box 3d
!     20 FORMAT(I0,X,3(XF10.6),2X,I0)
!     ! do i=1,8
!     !     write(10,20) i-1,rbox(i,:),0
!     ! enddo

!     Nmuffin_total=0

!     ! open(12,file='../../database_muffins/box.node',status='old')
!     open(12,file=trim(dir)//'/database_muffins/box.node',status='old')
!     read(12,*) Nmuffin
!     allocate(point_muffin(1:Nmuffin,1:3))
!     do ii=1,Nmuffin
!       read(12,*) dummy,point_muffin(ii,1),point_muffin(ii,2),point_muffin(ii,3)
!       write(10,20) Nmuffin_total+ii-1,point_muffin(ii,1)*box_x/2.0d0+(rbox(1,1)+box_x/2.0d0)&
!                                      ,point_muffin(ii,2)*box_y/2.0d0+(rbox(1,2)+box_y/2.0d0)&
!                                      ,point_muffin(ii,3)*box_z/2.0d0+(rbox(1,3)+box_z/2.0d0),5!10+k 
!     enddo
!     close(12)
!     Nmuffin_total=Nmuffin_total+Nmuffin
!     deallocate(point_muffin)

    
!     !! atoms muffin surface
!     ! do k=1,nbat
!     do k=iii,nbat
!         ! radius is average between calculated- empirical atomic radius
!         ! radius muffin is 3/4 of that
!         r=(PTABLE(at(k)%core)%rcalc+PTABLE(at(k)%core)%remp)/2.0d0 
!         ! if (p==1) r=PTABLE(p)%remp !! special cae H atom (too close from other atom.. ex SiH4 overlap)
!         ro=r*(3.0d0/4.0d0)
!         ! ro=r*(2.0d0/3.0d0)

!         i=at(k)%core
!         write(charI,"(I5)"), i
!         ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!         read(12,*) Nmuffin  
!         allocate(point_muffin(1:Nmuffin,1:3))
!         do ii=1,Nmuffin
!         read(12,*) dummy,point_muffin(ii,1),point_muffin(ii,2),point_muffin(ii,3)
!         enddo
!         close(12)
        

!         ro=1.0d0!1.5d0*ro!0.75d0!1.0d0!0.85d0!1.0d0
!         ! ro=ro*(2.0d0/3.0d0)!1.0d0!0.5d0!1.0d0!1.5d0*ro!0.75d0!1.0d0!0.85d0!1.0d0

!         do i=1,Nmuffin
!             !!! according to atom number place different radius of muffin
!             ! write(10,20) 8+Nmuffin_total+i-1,point_muffin(i,:)*ro+at(k)%c(:),1!10+k 
!             write(10,20) Nmuffin_total+i-1,point_muffin(i,:)*ro+at(k)%c(:),10+k 
!             ! write(10,20) 8+Nmuffin_total+i-1,point_muffin(i,:)*1.0d0+at(k)%c(:),0 
!             ! write(10,20) 8+Nmuffin_total+i-1,point_muffin(i,:)*0.6d0+at(k)%c(:),0 
!         end do

!         Nmuffin_total=Nmuffin_total+Nmuffin

!         deallocate(point_muffin)

!     end do










!     ! Nmuffin_total=Nmuffin_total+Nmuffin

!     ! if (nbat==1) Nmuffin_total=Nmuffin

    





!     ! open(12,file='graphene_primitive_itat.1.node',status='old')
!     ! open(12,file='trans-polyacetylene.1_new.node',status='old')
!     ! open(12,file='trans-polyacetylene_unitcell.1.node',status='old')
!     open(12,file=trim(name_unitcell)//'.node',status='old')
!     read(12,*) Nmuffin  
!     allocate(point_muffin(1:Nmuffin,1:3))
!     ! allocate(point_muffin(1:4853,1:3))
!     do ii=1,Nmuffin
!     read(12,*) dummy,point_muffin(ii,1),point_muffin(ii,2),point_muffin(ii,3)
!     enddo
!     close(12)

!     do i=1,Nmuffin
!       ! write(10,20) 8+Nmuffin_total+i-1,point_muffin(i,:)+at(k)%c(:),1!1000+k 
!       write(10,20) Nmuffin_total+i-1,point_muffin(i,:),1!1000+k 
!     end do


!     deallocate(point_muffin)









!     ! print *,Nmuffin_total

!     ! stop

!     ! !!! interstitial interior muffin layer
!     ! do k=1,nbat
!     !     ! radius is average between calculated- empirical atomic radius
!     !     ! radius muffin is 3/4 of that
!     !     r=(PTABLE(at(k)%core)%rcalc+PTABLE(at(k)%core)%remp)/2.0d0
!     !     !ro=r*(25.0d0/28.0d0) !(3.0d0/4.0d0+1.0d0/7.0d0)
!     !     ro=r*(3.0d0/4.0d0+1.0d0/6.0d0)
!     !     !ro=r*(5.0d0/6.0d0) !r*(2.0d0/3.0d0+1.0d0/6.0d0)

!     !     ! ro=r*(2.0d0/3.0d0+1.0d0/8.0d0)
!     !     ! ro=1.0d0!+1.0d0/6.0d0
!     !     do i=1,nbbranch2
!     ! !if (i/=nbbranch2) then
!     !     write(10,20) 8+Nmuffin_total+i-1,typeII(i,:)*ro+at(k)%c(:),0
!     !     !   else
!     !     !   write(10,20) 8+nbbranch1*nbat+nbbranch2*(k-1)+i,typeII(i,1)*r+at(k)%c(1),typeII(i,2)*r+at(k)%c(2),typeII(i,3)*r*1.00d0+at(k)%c(3),0
!     !     !   endif
!     ! end do
!     ! end do





!     ! stop



!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
!     !!!!!!!!!!!!!! FACES 
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') ""
!     write(10,'(A)') "# Part 2 - facet list"
!     write(10,'(A)') "# facet count, [boundary marker]"



!     ! write(10,*) 6+Nface*Nbat,1
!     ! write(10,*) 6+Nface_total,1
!     write(10,*) Nface_total,1

!     write(10,'(A)') "#list all facets one by one<<<<<<<<"
!     write(10,'(A)') "#First line: <# of polygons> [# of holes] [boundary marker]"
!     write(10,'(A)') "#Following lines list # of polygons:"
!     write(10,'(A)') "#<# of corners> <corner 1> <corner 2> ... <corner #>"
!     write(10,'(A)') "#..."
!     write(10,'(A)') "#Following lines list # of holes (if any):"
!     write(10,'(A)') "#<hole #> <x> <y> <z>"

!     ! ! Domain box 6 faces
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,0,1,5,4 !1,2,6,5 
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,0,1,2,3 !1,2,3,4 
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,4,5,6,7 !5,6,7,8 
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,2,3,7,6 !3,4,8,7 
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,0,3,7,4 !1,4,8,5 
!     ! write(10,*) 1,0,1
!     ! write(10,*) 4,1,2,6,5 !2,3,7,6

!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,1,5,4 !1,2,6,5 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,1,2,3 !1,2,3,4 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,4,5,6,7 !5,6,7,8 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,2,3,7,6 !3,4,8,7 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,0,3,7,4 !1,4,8,5 
!     ! write(10,*) 1,0,0
!     ! write(10,*) 4,1,2,6,5 !2,3,7,6

!     Nmuffin_total=0

!     ! open(12,file='../../database_muffins/box.node',status='old')
!     open(12,file=trim(dir)//'/database_muffins/box.node',status='old')
!     read(12,*) Nmuffin
!     close(12)
!     Nmuffin_total=Nmuffin_total+Nmuffin

!     ! open(12,file='../../database_muffins/box.face',status='old')
!     open(12,file=trim(dir)//'/database_muffins/box.face',status='old')
!     read(12,*) Nface
!     allocate(face_muffin(1:Nface,1:3))
!     do ii=1,Nface
!       read(12,*) dummy,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)
!       write(10,*) 1, 0, 1
!       write(10,*) 3,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)
!     enddo
!     close(12)
!     Nface_total=Nface_total+Nface
!     deallocate(face_muffin)

!     ! do k=1,6
!     !   write(charI,"(I5)"), k

!     !   open(12,file='../../database_muffins/f'//trim(adjustl(charI))//'.node',status='old')
!     !   read(12,*) Nmuffin
!     !   close(12)
!     !   Nmuffin_total=Nmuffin_total+Nmuffin

!     !   open(12,file='../../database_muffins/f'//trim(adjustl(charI))//'.face',status='old')
!     !   read(12,*) Nface
!     !   allocate(face_muffin(1:Nface,1:3))
!     !     do ii=1,Nface
!     !     read(12,*) dummy,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)
!     !     write(10,*) 1, 0, 1
!     !     write(10,*) 3,face_muffin(ii,1)+Nmuffin_total-Nmuffin,face_muffin(ii,2)+Nmuffin_total-Nmuffin&
!     !                   ,face_muffin(ii,3)+Nmuffin_total-Nmuffin
!     !     enddo
!     !   close(12)
!     !   Nface_total=Nface_total+Nface
!     !   deallocate(face_muffin)
!     ! enddo









!     ! do i=1,Nbat
!     !     do ii=1,Nface
!     !         write(10,*) 1, 0, 0
!     !         write(10,*) 3,face_muffin(ii,1)+8+(i-1)*Nmuffin,face_muffin(ii,2)+8+(i-1)*Nmuffin,face_muffin(ii,3)+8+(i-1)*Nmuffin
!     !     enddo
!     ! enddo

    
!     ! do i=1,Nbat
!     do i=iii,Nbat

!         ! if (i>3) then
!             ! l=at(i-1)%core
!             l=at(i)%core
!             write(charI,"(I5)"), l
!             ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!             open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3n',status='old')
!             read(12,*) Nmuffin
!             close(12)
!             Nmuffin_total=Nmuffin_total+Nmuffin
!         ! endif

!         ! print *,Nmuffin_total

!         k=at(i)%core
!         write(charI,"(I5)"), k
!         ! open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         open(12,file=trim(dir)//'/database_muffins/at_'//trim(adjustl(charI))//'.3f',status='old')
!         read(12,*) Nface
!         allocate(face_muffin(1:Nface,1:3))
!         do ii=1,Nface
!         read(12,*) dummy,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)

!         write(10,*) 1, 0, 1
!         ! write(10,*) 3,face_muffin(ii,1)+8+Nmuffin_total,face_muffin(ii,2)+8+Nmuffin_total,face_muffin(ii,3)+8+Nmuffin_total
!         write(10,*) 3,face_muffin(ii,1)+Nmuffin_total-Nmuffin&
!                      ,face_muffin(ii,2)+Nmuffin_total-Nmuffin&
!                      ,face_muffin(ii,3)+Nmuffin_total-Nmuffin

!         ! if (ii==160) print *,face_muffin(ii,1)+8+Nmuffin_total,face_muffin(ii,2)+8+Nmuffin_total,face_muffin(ii,3)+8+Nmuffin_total
        
!         enddo
!         close(12)

!         deallocate(face_muffin)

!     enddo







!     ! Nmuffin_total=Nmuffin_total+Nmuffin


!     ! open(12,file='graphene_primitive_itat.1.face',status='old')
!     ! open(12,file='trans-polyacetylene.1_new.face',status='old')
!     ! open(12,file='trans-polyacetylene_unitcell.1.face',status='old')
!     open(12,file=trim(name_unitcell)//'.face',status='old')
!     read(12,*) Nface
!     allocate(face_muffin(1:Nface,1:3))
!     do ii=1,Nface
!     read(12,*) dummy,face_muffin(ii,1),face_muffin(ii,2),face_muffin(ii,3)

!     write(10,*) 1, 0, 1
!     ! write(10,*) 3,face_muffin(ii,1)+8+Nmuffin_total,face_muffin(ii,2)+8+Nmuffin_total,face_muffin(ii,3)+8+Nmuffin_total
!     write(10,*) 3,face_muffin(ii,1)+Nmuffin_total,face_muffin(ii,2)+Nmuffin_total,face_muffin(ii,3)+Nmuffin_total
    
!     enddo
!     close(12)

!     deallocate(face_muffin)


!     ! stop



!     !!!!!!!!!!!!!!!!!!!!
!     !!!! Holes !!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') 
!     write(10,'(A)') "# Part 3 - onle hole count"
!     write(10,'(A)') "#Following lines list # of holes:"
!     write(10,'(A)') "#<hole #> <x> <y> <z>"
!     ! write(10,*) nbat
!     ! do i=1,nbat
!     ! write(10,'(I0,X,3(XF10.6))') i, at(i)%c(:)
!     ! enddo
!     write(10,*) 0


!     !!!!!!!!!!!!!!!!!!!!
!     !!!! Region !!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!
!     write(10,'(A)') 
!     write(10,'(A)') "# Part 4 - one line region count"
!     write(10,'(A)') "#Following lines list # of region attributes:"
!     write(10,'(A)') "#<region #> <x> <y> <z> <region number> <region attribute>"
!     write(10,*) 0

!     close(10)






!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!     !!!!!!!!!  tetgen  !!!!!!!!!!!!!!!!!!
!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


!     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!     allocate(character(len=50) :: line)

!     !! q refine  - h for help
!     !! V for statistics !! k is vtk 
!     ! line='tetgen -pq'//trim(qtetgen)//'efkV '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'efkVY '//trim(name)//'.poly'
!     line='tetgen -p/0.05q'//trim(qtetgen)//'efkVY '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'efkVYm '//trim(name)//'.poly'
!     ! line='tetgen -pq'//trim(qtetgen)//'ef '//trim(name)//'.poly'  
!     print *,line
!     call execute_command_line(line)

!     deallocate(line,charI)
!     deallocate(Nmuffin,Nmuffin_total,Nface,Nface_total,dummy,i,k,ii,l)
!     deallocate(dedge,rbox)
!     deallocate(box_x,box_y,box_z)
!     ! deallocate(iii)
!     ! deallocate(nbbranch2)
!     ! deallocate(typeII)

!   end subroutine set_mesh_2



!   subroutine set_higher_degree_polynomials(Nn,Ne,Nlocal,point,ele,color,Nbc,BC,name,dgr_fem)
!     integer,intent(out) :: Nn,Ne
!     integer,intent(inout) :: Nlocal
!     double precision,dimension(:,:),allocatable,intent(out) :: point
!     integer,dimension(:,:),allocatable,intent(out) :: ele
!     integer,dimension(:),allocatable,intent(out) :: color
!     integer,intent(inout) :: Nbc
!     integer,dimension(:),allocatable,intent(out) :: BC
!     character(len=*), intent(in) :: name,dgr_fem

!     integer,allocatable :: i,k,l,ii,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:,:),allocatable :: edge0,face0
!     double precision,dimension(:,:),allocatable :: point0,pointe0
!     integer,dimension(:),allocatable :: color0,colore0
!     double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz

!     allocate(i,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)

!     open(10,file=trim(name)//'.1.edge',status='old')
!     read (10,*) Ng0
!     allocate(edge0(1:Ng0,1:2))
!     do i=1,Ng0
!         read(10,*) dummy0,edge1,edge2
!         edge0(i,1)=edge1+1
!         edge0(i,2)=edge2+1
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.node',status='old')
!     read(10,*) Nn0
!     allocate(point0(1:Nn0,1:3))
!     ! allocate(color(1:Nn0))
!     do i=1,Nn0
!         read(10,*) dummy0, point0(i,1), point0(i,2), point0(i,3)!, color(i)
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.ele',status='old')
!     read(10,*) Ne
!     allocate(ele(1:Ne,1:Nlocal))
!     do i=1,Ne
!     read(10,*) dummy0,g01,g02,g03,g04
!     ele(i,1)=g01+1
!     ele(i,2)=g02+1
!     ele(i,3)=g03+1
!     ele(i,4)=g04+1
!     end do
!     close(10)


!     open(10,file=trim(name)//'.1.face',status='old')
!     read (10,*) Nf0
!     allocate(face0(1:Nf0,1:3))
!     do i=1,Nf0
!         read(10,*) dummy0,face1,face2,face3
!         face0(i,1)=face1+1
!         face0(i,2)=face2+1
!         face0(i,3)=face3+1
!     enddo
!     close(10)



!     x_min = minval(point0(:,1))
!     x_max = maxval(point0(:,1))
!     y_min = minval(point0(:,2))
!     y_max = maxval(point0(:,2))
!     z_min = minval(point0(:,3))
!     z_max = maxval(point0(:,3))

!     allocate(color0(1:Nn0))
!     color0=0


!     allocate(BC(0))
!     Nbc=0
!     do i=1,Nn0
!         if ((abs(point0(i,1)-x_min)<1.0d-6).or.(abs(point0(i,1)-x_max)<1.0d-6).or.(abs(point0(i,2)-y_min)<1.0d-6).or.&
!             (abs(point0(i,2)-y_max)<1.0d-6).or.(abs(point0(i,3)-z_min)<1.0d-6).or.(abs(point0(i,3)-z_max)<1.0d-6)) then
!             color0(i)=111
!             BC=[BC,(/i/)]
!             Nbc=Nbc+1
!         end if
!     enddo


!     if (dgr_fem=='p2') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p2 !!!!!!!!!!!!!!!!!!!! !!! Could be accelerated by MPI or CUDA
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  
!       allocate(pointe0(1:Ng0,1:3))
!       allocate(colore0(1:Ng0))
!       ! allocate(colore_face(1:Ng))
  
  
!       colore0(:)=0
!       ! colore_face0(:)=0
  
!       do i=1,Ng0
!           pointe0(i,1)=(point0(edge0(i,1),1)+point0(edge0(i,2),1))/2.0d0
!           pointe0(i,2)=(point0(edge0(i,1),2)+point0(edge0(i,2),2))/2.0d0
!           pointe0(i,3)=(point0(edge0(i,1),3)+point0(edge0(i,2),3))/2.0d0
  
!           if ((color0(edge0(i,1))==111).and.(color0(edge0(i,2))==111)) then
!               if ((abs(pointe0(i,1)-x_min)<1.0d-6).or.(abs(pointe0(i,1)-x_max)<1.0d-6).or.(abs(pointe0(i,2)-y_min)<1.0d-6).or.&
!                   (abs(pointe0(i,2)-y_max)<1.0d-6).or.(abs(pointe0(i,3)-z_min)<1.0d-6).or.(abs(pointe0(i,3)-z_max)<1.0d-6)) then
!                       colore0(i)=111
!                       BC=[BC,(/i+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!           end if
      
!       enddo
  
  
!       Nn=Nn0+Ng0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)/=111) then
!               color(i)=0
!           else
!               color(i)=111
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)/=111) then
!               color(i+Nn0)=0
!           else
!               color(i+Nn0)=111
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo

!       allocate(pointex(1:Ne,1:6))
!       allocate(pointey(1:Ne,1:6))
!       allocate(pointez(1:Ne,1:6))

!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,2)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,2)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,3)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,3)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,3)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,4)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,4)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,4)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,5)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,5)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,5)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,6)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))

!       ii=0
!       do i=1,Ne
!         do l=1,6
!             do k=1,Ng0
!                 if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
!                                         .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
!                     ele(i,l+4)=k+Nn0
!                     ii=ii+1
!                 endif
!             enddo
!         enddo
!       enddo

!       if (ii/=Ne*6) then
!         print *,'fail to build p2 elements'
!         stop
!       end if

!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
  
  
!       ! do i=1,Ne
!       !     do k=1,Ng0
!       !         if (comp((/ele(i,1),ele(i,2)/),edge0(k,:))==2) then
!       !             ele(i,5)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,6)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,7)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,8)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,9)=Nn0+k
!       !         else if (comp((/ele(i,3),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,10)=Nn0+k
!       !         endif
!       !     enddo
!       ! enddo

!     else if (dgr_fem=='p3') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p3 !!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
!       ! allocate(pointe(1:(Ng*2+Nf),1:3))
!       allocate(pointe0(1:(Ng0*2+Nf0),1:3))
!       allocate(colore0(1:(Ng0*2+Nf0)))
!       ! allocate(colore_face(1:Ng))
  
!       colore0(:)=0
  
!       do i=0,Ng0*2-1,2
!           pointe0(i+1,1)=point0(edge0(i/2+1,1),1)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+1,2)=point0(edge0(i/2+1,1),2)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+1,3)=point0(edge0(i/2+1,1),3)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
!           pointe0(i+2,1)=point0(edge0(i/2+1,1),1)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+2,2)=point0(edge0(i/2+1,1),2)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+2,3)=point0(edge0(i/2+1,1),3)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
  
!           if ((color0(edge0(i/2+1,1))==111).and.(color0(edge0(i/2+1,2))==111)) then
!               if ((abs(pointe0(i+1,1)-x_min)<1.0d-6).or.(abs(pointe0(i+1,1)-x_max)<1.0d-6).or.(abs(pointe0(i+1,2)-y_min)<1.0d-6).or.&
!                   (abs(pointe0(i+1,2)-y_max)<1.0d-6).or.(abs(pointe0(i+1,3)-z_min)<1.0d-6).or.(abs(pointe0(i+1,3)-z_max)<1.0d-6)) then
!                       colore0(i+1)=111
!                       BC=[BC,(/i+1+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!               if ((abs(pointe0(i+2,1)-x_min)<1.0d-6).or.(abs(pointe0(i+2,1)-x_max)<1.0d-6).or.(abs(pointe0(i+2,2)-y_min)<1.0d-6).or.&
!                   (abs(pointe0(i+2,2)-y_max)<1.0d-6).or.(abs(pointe0(i+2,3)-z_min)<1.0d-6).or.(abs(pointe0(i+2,3)-z_max)<1.0d-6)) then
!                       colore0(i+2)=111
!                       BC=[BC,(/i+2+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!           end if
!       enddo
  
!       do i=1,Nf0
!           pointe0(2*Ng0+i,1)=1.0d0/3.0d0*(point0(face0(i,1),1)+point0(face0(i,2),1)+point0(face0(i,3),1))
!           pointe0(2*Ng0+i,2)=1.0d0/3.0d0*(point0(face0(i,1),2)+point0(face0(i,2),2)+point0(face0(i,3),2))
!           pointe0(2*Ng0+i,3)=1.0d0/3.0d0*(point0(face0(i,1),3)+point0(face0(i,2),3)+point0(face0(i,3),3))
  
!           if ((color0(face0(i,1))==111).and.(color0(face0(i,2))==111).and.(color0(face0(i,3))==111)) then
!               if ((abs(pointe0(i,1)-x_min)<1.0d-6).or.(abs(pointe0(i,1)-x_max)<1.0d-6).or.(abs(pointe0(i,2)-y_min)<1.0d-6).or.&
!                   (abs(pointe0(i,2)-y_max)<1.0d-6).or.(abs(pointe0(i,3)-z_min)<1.0d-6).or.(abs(pointe0(i,3)-z_max)<1.0d-6)) then
  
!                   colore0(i+Ng0*2)=111
!                   BC=[BC,(/i+Nn0+Ng0*2/)]
!                   Nbc=Nbc+1
  
!               end if
!           end if
  
!       enddo
  
!       Nn=Nn0+Ng0*2+Nf0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)/=111) then
!               color(i)=0
!           else
!               color(i)=111
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0*2+Nf0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)/=111) then
!               color(i+Nn0)=0
!           else
!               color(i+Nn0)=111
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo
  
  
!       allocate(pointex(1:Ne,1:12))
!       allocate(pointey(1:Ne,1:12))
!       allocate(pointez(1:Ne,1:12))
  
!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,2)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,2)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,3)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,3)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,3)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,4)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,4)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,4)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,5)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,5)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,5)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,6)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,7)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,7)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,7)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,8)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,8)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,8)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,9)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,9)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,9)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
  
!       pointex(:,10)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,10)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,10)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,11)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,11)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,11)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
!       pointex(:,12)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,12)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,12)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
  
  
!       ii=0
!       do i=1,Ne
!           do l=1,12
!               do k=1,2*Ng0
!                   if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
!                                           .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
!                       ele(i,l+4)=k+Nn0
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*12) then
!         print *,'fail to build p2 elements at edge points'
!         stop
!       end if
  
  
  
  
  
!       allocate(pointfx(1:Ne,1:4))
!       allocate(pointfy(1:Ne,1:4))
!       allocate(pointfz(1:Ne,1:4))
  
  
!       pointfx(:,1)=1.0d0/3.0d0*(point0(ele(:,2),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,1)=1.0d0/3.0d0*(point0(ele(:,2),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,1)=1.0d0/3.0d0*(point0(ele(:,2),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,2)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,2)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,2)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,3)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,4),1))
!       pointfy(:,3)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,4),2))
!       pointfz(:,3)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,4),3))
!       pointfx(:,4)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,3),1))
!       pointfy(:,4)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,3),2))
!       pointfz(:,4)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,3),3))
  
  
!       ! allocate(node(1:Ne,1:4))
  
!       ii=0
!       do i=1,Ne
!           do l=1,4
!               do k=1,Nf0
!                   if ((abs(pointfx(i,l)-point(k+Nn0+Ng0*2,1))<1.0d-6).and.(abs(pointfy(i,l)-point(k+Nn0+Ng0*2,2))<1.0d-6)&
!                                           .and.(abs(pointfz(i,l)-point(k+Nn0+Ng0*2,3))<1.0d-6)) then
!                       ele(i,l+16)=k+Nn0+Ng0*2
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*4) then
!         print *,'fail to build p2 elements at face points'
!         stop
!       end if
  
!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
!       deallocate(pointfx)
!       deallocate(pointfy)
!       deallocate(pointfz)
  
      
!       end if !!! end p2/p3 selection


!       deallocate(edge0)
!       deallocate(point0)
!       deallocate(color0)
!       deallocate(face0)
!       deallocate(pointe0)
!       deallocate(colore0)
      

!       deallocate(i,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!       deallocate(x_min,x_max,y_min,y_max,z_min,z_max)


!   end subroutine set_higher_degree_polynomials




!   subroutine set_higher_degree_polynomials_2(Nn,Nnn,Ne,Nlocal,point,ele,color,color_element,Nbc,Bc,name,dgr_fem)
!     integer,intent(out) :: Nn,Nnn,Ne
!     integer,intent(inout) :: Nlocal
!     double precision,dimension(:,:),allocatable,intent(inout) :: point
!     integer,dimension(:,:),allocatable,intent(inout) :: ele
!     integer,dimension(:),allocatable,intent(inout) :: color,color_element
!     integer,intent(inout) :: Nbc
!     integer,dimension(:),allocatable,intent(out) :: BC
!     character(len=*), intent(in) :: name,dgr_fem


!     integer,allocatable :: i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:,:),allocatable :: edge0,face0
!     double precision,dimension(:,:),allocatable :: point0,pointe0
!     integer,dimension(:),allocatable :: color0,colore0,color00
!     double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz

!     integer :: Ng0_pbc,Ne_pbc,Nn0_pbc
!     integer,dimension(:),allocatable :: edge0_pbc,ele_pbc
!     double precision,dimension(:,:),allocatable :: point0_pbc

!     integer,dimension(:),allocatable :: perm,temp_perm,invperm
!     integer,allocatable :: nb_perm

!     allocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)
!     allocate(nb_perm)

!     open(10,file=trim(name)//'.1.edge',status='old')
!     read (10,*) Ng0
!     allocate(edge0(1:Ng0,1:2))
!     do i=1,Ng0
!         read(10,*) dummy0,edge1,edge2
!         edge0(i,1)=edge1+1
!         edge0(i,2)=edge2+1
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.node',status='old')
!     read(10,*) Nn0
!     allocate(point0(1:Nn0,1:3))
!     allocate(color00(1:Nn0))
!     do i=1,Nn0
!         read(10,*) dummy0, point0(i,1), point0(i,2), point0(i,3), color00(i)
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.ele',status='old')
!     read(10,*) Ne
!     allocate(ele(1:Ne,1:Nlocal))
!     do i=1,Ne
!     read(10,*) dummy0,g01,g02,g03,g04
!     ele(i,1)=g01+1
!     ele(i,2)=g02+1
!     ele(i,3)=g03+1
!     ele(i,4)=g04+1
!     end do
!     close(10)


!     open(10,file=trim(name)//'.1.face',status='old')
!     read (10,*) Nf0
!     allocate(face0(1:Nf0,1:3))
!     do i=1,Nf0
!         read(10,*) dummy0,face1,face2,face3
!         face0(i,1)=face1+1
!         face0(i,2)=face2+1
!         face0(i,3)=face3+1
!     enddo
!     close(10)



!     x_min = minval(point0(:,1))
!     x_max = maxval(point0(:,1))
!     y_min = minval(point0(:,2))
!     y_max = maxval(point0(:,2))
!     z_min = minval(point0(:,3))
!     z_max = maxval(point0(:,3))

!     allocate(color0(1:Nn0))
!     color0=0


    
!     do i=1,Nn0
!         if ((abs(point0(i,1)-x_min)<1.0d-5).or.(abs(point0(i,1)-x_max)<1.0d-5).or.(abs(point0(i,2)-y_min)<1.0d-5).or.&
!             (abs(point0(i,2)-y_max)<1.0d-5).or.(abs(point0(i,3)-z_min)<1.0d-5).or.(abs(point0(i,3)-z_max)<1.0d-5)) then
!             color0(i)=111
!         else if (color00(i)==1) then
!             color0(i)=1
!         end if
!     enddo



!     ! open(10,file='trans-polyacetylene_unitcell.1_new.edge',status='old')
!     ! read (10,*) Ng0_pbc
!     ! allocate(edge0_pbc(1:Ng0_pbc,1:2))
!     ! do i=1,Ng0_pbc
!     !     read(10,*) dummy0,edge1,edge2
!     !     edge0_pbc(i,1)=edge1+1
!     !     edge0_pbc(i,2)=edge2+1
!     ! enddo
!     ! close(10)

!     ! open(10,file='trans-polyacetylene_unitcell.1_new.ele',status='old')
!     ! read(10,*) Ne_pbc
!     ! allocate(ele_pbc(1:Ne_pbc,1:Nlocal))
!     ! do i=1,Ne_pbc
!     ! read(10,*) dummy0,g01,g02,g03,g04
!     ! ele_pbc(i,1)=g01+1
!     ! ele_pbc(i,2)=g02+1
!     ! ele_pbc(i,3)=g03+1
!     ! ele_pbc(i,4)=g04+1
!     ! end do
!     ! close(10)


!     ! open(10,file='trans-polyacetylene_unitcell.1_new.node',status='old')
!     ! read(10,*) Nn0_pbc
!     ! allocate(point0_pbc(1:Nn0_pbc,1:3))
!     ! ! allocate(color00(1:Nn0))
!     ! do i=1,Nn0_pbc
!     !     read(10,*) dummy0, point0_pbc(i,1), point0_pbc(i,2), point0_pbc(i,3)!, color00(i)
!     ! enddo
!     ! close(10)





!     if (dgr_fem=='p2') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p2 !!!!!!!!!!!!!!!!!!!! !!! Could be accelerated by MPI or CUDA
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  
!       allocate(pointe0(1:Ng0,1:3))
!       allocate(colore0(1:Ng0))
!       ! allocate(colore_face(1:Ng))
  
  
!       colore0(:)=0
!       ! colore_face0(:)=0
  

!       do i=1,Ng0
!           pointe0(i,1)=(point0(edge0(i,1),1)+point0(edge0(i,2),1))/2.0d0
!           pointe0(i,2)=(point0(edge0(i,1),2)+point0(edge0(i,2),2))/2.0d0
!           pointe0(i,3)=(point0(edge0(i,1),3)+point0(edge0(i,2),3))/2.0d0
  
!           if ((color0(edge0(i,1))==111).and.(color0(edge0(i,2))==111)) then

!               if ((abs(pointe0(i,1)-x_min)<1.0d-5).or.(abs(pointe0(i,1)-x_max)<1.0d-5).or.(abs(pointe0(i,2)-y_min)<1.0d-5).or.&
!                   (abs(pointe0(i,2)-y_max)<1.0d-5).or.(abs(pointe0(i,3)-z_min)<1.0d-5).or.(abs(pointe0(i,3)-z_max)<1.0d-5)) then

!                       colore0(i)=111

!               end if
          
!           else if ((color0(edge0(i,1))==1).and.(color0(edge0(i,2))==1)) then

!             colore0(i)=1

!           end if
      
!       enddo

  
!       Nn=Nn0+Ng0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))

      

!       nb_perm=0
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)==111) then
!               color(i)=111
              
!           else if (color0(i)==1) then
!               color(i)=1
!               nb_perm=nb_perm+1
!           else
!               color(i)=0
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo

!       do i=1,Ng0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)==111) then
!               color(i+Nn0)=111
              
!           else if (colore0(i)==1) then
!               color(i+Nn0)=1
!               nb_perm=nb_perm+1
!           else
!               color(i+Nn0)=0
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo

!       allocate(pointex(1:Ne,1:6))
!       allocate(pointey(1:Ne,1:6))
!       allocate(pointez(1:Ne,1:6))

!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,2)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,2)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,3)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,3)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,3)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,4)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,4)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,4)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,5)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,5)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,5)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,6)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))

!       ii=0
!       do i=1,Ne
!         do l=1,6
!             do k=1,Ng0
!                 if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-5).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-5)&
!                                         .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-5)) then
!                     ele(i,l+4)=k+Nn0
!                     ii=ii+1
!                 endif
!             enddo
!         enddo
!       enddo

!       if (ii/=Ne*6) then
!         print *,'fail to build p2 elements'
!         stop
!       end if

!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)

  
!       ! do i=1,Ne
!       !     do k=1,Ng0
!       !         if (comp((/ele(i,1),ele(i,2)/),edge0(k,:))==2) then
!       !             ele(i,5)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,6)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,7)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,8)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,9)=Nn0+k
!       !         else if (comp((/ele(i,3),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,10)=Nn0+k
!       !         endif
!       !     enddo
!       ! enddo

!       allocate(color_element(Ne))
!       color_element=0
!       do i=1,Ne
!         if ((color(ele(i,1))==1).and.(color(ele(i,2))==1).and.(color(ele(i,3))==1).and.(color(ele(i,4))==1)) then
!           color_element(i)=1
!         end if
!       enddo


!       Nnn=nb_perm

!       allocate(perm(Nn))
!       perm(:)=0
!       j=0
!       do i=1,Nn
!         if (color(i)==1) then
!           j=j+1
!           perm(j)=i
!         end if
!       enddo

!       allocate(temp_perm(Nn))
!       temp_perm(:)=0
!       do i=1,Nnn
!         temp_perm(perm(i))=1
!       enddo

!       j=0
!       do i=1,Nn
!         if (temp_perm(i)==0) then
!           j=j+1
!           perm(Nnn+j)=i
!         end if
!       enddo


!       point(:,:) = point(perm(:),:)  !!!! Amazing Fortran!!
!       color(:)   = color(perm(:))

!       allocate(invperm(Nn))
!       invperm(:)=0
!       do i=1,Nn
!         invperm(perm(i))=i
!       enddo


!       do i=1,Ne
!         do ii=1,Nlocal
!           ele(i,ii)=invperm(ele(i,ii))
!         enddo
!       enddo


!       deallocate(perm)
!       deallocate(temp_perm)
!       deallocate(invperm)

!       allocate(BC(0))
!       Nbc=0
!       do i=1,Nn
!         if (color(i)==111) then
!           BC=[BC,(/i/)]
!           Nbc=Nbc+1
!         end if
!       enddo


!     else if (dgr_fem=='p3') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p3 !!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
!       ! allocate(pointe(1:(Ng*2+Nf),1:3))
!       allocate(pointe0(1:(Ng0*2+Nf0),1:3))
!       allocate(colore0(1:(Ng0*2+Nf0)))
!       ! allocate(colore_face(1:Ng))

!       colore0=0
  
!       colore0(:)=0
  
!       do i=0,Ng0*2-1,2
!           pointe0(i+1,1)=point0(edge0(i/2+1,1),1)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+1,2)=point0(edge0(i/2+1,1),2)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+1,3)=point0(edge0(i/2+1,1),3)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
!           pointe0(i+2,1)=point0(edge0(i/2+1,1),1)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+2,2)=point0(edge0(i/2+1,1),2)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+2,3)=point0(edge0(i/2+1,1),3)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
  
!         ! if ((color0(edge0(i/2+1,1))==111).and.(color0(edge0(i/2+1,2))==111)) then

!         !     if ((abs(pointe0(i+1,1)-x_min)<1.0d-5).or.(abs(pointe0(i+1,1)-x_max)<1.0d-5).or.(abs(pointe0(i+1,2)-y_min)<1.0d-5).or.&
!         !         (abs(pointe0(i+1,2)-y_max)<1.0d-5).or.(abs(pointe0(i+1,3)-z_min)<1.0d-5).or.(abs(pointe0(i+1,3)-z_max)<1.0d-5)) then
!         !             colore0(i+1)=111

!         !     end if
!         !     if ((abs(pointe0(i+2,1)-x_min)<1.0d-5).or.(abs(pointe0(i+2,1)-x_max)<1.0d-5).or.(abs(pointe0(i+2,2)-y_min)<1.0d-5).or.&
!         !         (abs(pointe0(i+2,2)-y_max)<1.0d-5).or.(abs(pointe0(i+2,3)-z_min)<1.0d-5).or.(abs(pointe0(i+2,3)-z_max)<1.0d-5)) then
!         !             colore0(i+2)=111

!         !     end if

!         ! else if ((color0(edge0(i/2+1,1))==1).and.(color0(edge0(i/2+1,2))==1)) then
!         if ((color0(edge0(i/2+1,1))==1).and.(color0(edge0(i/2+1,2))==1)) then

!             ! if ((abs(pointe0(i+1,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+1,1)-1.227498d0)<1.0d-5)) then

!                 colore0(i+1)=1

!             ! else if ((abs(pointe0(i+2,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+2,1)-1.227498d0)<1.0d-5)) then
              
!                 colore0(i+2)=1

!             ! end if

!         end if
!       enddo
  
!       do i=1,Nf0
!           pointe0(2*Ng0+i,1)=1.0d0/3.0d0*(point0(face0(i,1),1)+point0(face0(i,2),1)+point0(face0(i,3),1))
!           pointe0(2*Ng0+i,2)=1.0d0/3.0d0*(point0(face0(i,1),2)+point0(face0(i,2),2)+point0(face0(i,3),2))
!           pointe0(2*Ng0+i,3)=1.0d0/3.0d0*(point0(face0(i,1),3)+point0(face0(i,2),3)+point0(face0(i,3),3))
  
!           ! if ((color0(face0(i,1))==111).and.(color0(face0(i,2))==111).and.(color0(face0(i,3))==111)) then
!           !     if ((abs(pointe0(2*Ng0+i,1)-x_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-x_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,2)-y_min)<1.0d-5).or.&
!           !         (abs(pointe0(2*Ng0+i,2)-y_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_max)<1.0d-5)) then
  
!           !         colore0(i+Ng0*2)=111

  
!           !     end if
!           ! else if ((color0(face0(i,1))==1).and.(color0(face0(i,2))==1).and.(color0(face0(i,3))==1)) then
!           if ((color0(face0(i,1))==1).and.(color0(face0(i,2))==1).and.(color0(face0(i,3))==1)) then

!               ! if ((abs(pointe0(2*Ng0+i,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-1.227498d0)<1.0d-5)) then

!                   colore0(i+Ng0*2)=1

!               ! end if
!           end if
  
!       enddo
  
!       Nn=Nn0+Ng0*2+Nf0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))

!       nb_perm=0
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)==111) then
!               color(i)=111
!           else if (color0(i)==1) then
!               color(i)=1
!               nb_perm=nb_perm+1
!           else
!               color(i)=0
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0*2+Nf0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)==111) then
!               color(i+Nn0)=111
!           else if (colore0(i)==1) then
!               color(i+Nn0)=1
!               nb_perm=nb_perm+1
!           else
!               color(i+Nn0)=0
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo
  
  
!       allocate(pointex(1:Ne,1:12))
!       allocate(pointey(1:Ne,1:12))
!       allocate(pointez(1:Ne,1:12))
  
!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,2)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,2)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,3)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,3)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,3)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,4)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,4)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,4)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,5)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,5)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,5)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,6)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,7)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,7)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,7)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,8)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,8)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,8)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,9)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,9)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,9)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
  
!       pointex(:,10)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,10)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,10)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,11)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,11)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,11)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
!       pointex(:,12)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,12)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,12)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
  
  
  
!       ii=0
!       do i=1,Ne
!           do l=1,12
!               do k=1,2*Ng0
!                   if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
!                                           .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
!                       ele(i,l+4)=k+Nn0
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*12) then
!         print *,'fail to build p2 elements at edge points'
!         stop
!       end if
  
  
  
  
  
!       allocate(pointfx(1:Ne,1:4))
!       allocate(pointfy(1:Ne,1:4))
!       allocate(pointfz(1:Ne,1:4))
  
  
!       pointfx(:,1)=1.0d0/3.0d0*(point0(ele(:,2),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,1)=1.0d0/3.0d0*(point0(ele(:,2),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,1)=1.0d0/3.0d0*(point0(ele(:,2),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,2)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,2)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,2)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,3)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,4),1))
!       pointfy(:,3)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,4),2))
!       pointfz(:,3)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,4),3))
!       pointfx(:,4)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,3),1))
!       pointfy(:,4)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,3),2))
!       pointfz(:,4)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,3),3))
  
  
!       ! allocate(node(1:Ne,1:4))
  
!       ii=0
!       do i=1,Ne
!           do l=1,4
!               do k=1,Nf0
!                   if ((abs(pointfx(i,l)-point(k+Nn0+Ng0*2,1))<1.0d-6).and.(abs(pointfy(i,l)-point(k+Nn0+Ng0*2,2))<1.0d-6)&
!                                           .and.(abs(pointfz(i,l)-point(k+Nn0+Ng0*2,3))<1.0d-6)) then
!                       ele(i,l+16)=k+Nn0+Ng0*2
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*4) then
!         print *,'fail to build p2 elements at face points'
!         stop
!       end if
  
!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
!       deallocate(pointfx)
!       deallocate(pointfy)
!       deallocate(pointfz)


!       allocate(color_element(Ne))
!       color_element=0
!       do i=1,Ne
!         if ((color(ele(i,1))==1).and.(color(ele(i,2))==1).and.(color(ele(i,3))==1).and.(color(ele(i,4))==1)) then
!           color_element(i)=1
!         end if
!       enddo


!       Nnn=nb_perm

!       allocate(perm(Nn))
!       perm(:)=0
!       j=0
!       do i=1,Nn
!         if (color(i)==1) then
!           j=j+1
!           perm(j)=i
!         end if
!       enddo

!       allocate(temp_perm(Nn))
!       temp_perm(:)=0
!       do i=1,Nnn
!         temp_perm(perm(i))=1
!       enddo

!       j=0
!       do i=1,Nn
!         if (temp_perm(i)==0) then
!           j=j+1
!           perm(Nnn+j)=i
!         end if
!       enddo

!       point(:,:) = point(perm(:),:)
!       color(:)   = color(perm(:))


!       allocate(invperm(Nn))
!       invperm(:)=0
!       do i=1,Nn
!         invperm(perm(i))=i
!       enddo


!       do i=1,Ne
!         do ii=1,Nlocal
!           ele(i,ii)=invperm(ele(i,ii))
!         enddo
!       enddo

!       deallocate(perm)
!       deallocate(temp_perm)
!       deallocate(invperm)


!       do i=1,Nn
!         if ((abs(point(i,1)-x_min)<1.0d-5).or.(abs(point(i,1)-x_max)<1.0d-5).or.(abs(point(i,2)-y_min)<1.0d-5).or.&
!             (abs(point(i,2)-y_max)<1.0d-5).or.(abs(point(i,3)-z_min)<1.0d-5).or.(abs(point(i,3)-z_max)<1.0d-5)) then
!             color(i)=111
!         ! else if (color00(i)==1) then
!         !     color0(i)=1
!         end if
!       enddo

!       allocate(BC(0))
!       Nbc=0
!       do i=1,Nn
!         if (color(i)==111) then
!           BC=[BC,(/i/)]
!           Nbc=Nbc+1
!         end if
!       enddo

  
      
!       end if !!! end p2/p3 selection


!       deallocate(edge0)
!       deallocate(point0)
!       deallocate(color0)
!       deallocate(face0)
!       deallocate(pointe0)
!       deallocate(colore0)
      

!       deallocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!       deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
!       deallocate(nb_perm)


!   end subroutine set_higher_degree_polynomials_2




!   subroutine set_higher_degree_polynomials_2_2(Nnn,Nee,Nlocal,point,ele,color,color_element,Nbc,Bc,name,dgr_fem)
!     !!!!!!!!!!!!!!!!!
!     !!! only compute p2/p3 on the unit-cell mesh
!     !!!!!!!!!!!!!!!!!
!     integer,intent(out) :: Nnn,Nee
!     integer,intent(inout) :: Nlocal
!     double precision,dimension(:,:),allocatable,intent(inout) :: point
!     integer,dimension(:,:),allocatable,intent(inout) :: ele
!     integer,dimension(:),allocatable,intent(inout) :: color,color_element
!     integer,intent(inout) :: Nbc
!     integer,dimension(:),allocatable,intent(out) :: BC
!     character(len=*), intent(in) :: name,dgr_fem


!     integer,allocatable :: i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:,:),allocatable :: edge0,face0
!     double precision,dimension(:,:),allocatable :: point0,pointe0
!     integer,dimension(:),allocatable :: color0,colore0,color00
!     double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz

!     integer :: Ng0_pbc,Ne_pbc,Nn0_pbc
!     integer,dimension(:),allocatable :: edge0_pbc,ele_pbc
!     double precision,dimension(:,:),allocatable :: point0_pbc

!     integer,dimension(:),allocatable :: perm,temp_perm,invperm
!     integer,allocatable :: nb_perm

!     allocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)
!     allocate(nb_perm)

!     open(10,file=trim(name)//'.edge',status='old')
!     read (10,*) Ng0
!     allocate(edge0(1:Ng0,1:2))
!     do i=1,Ng0
!         read(10,*) dummy0,edge1,edge2
!         edge0(i,1)=edge1+1
!         edge0(i,2)=edge2+1
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.node',status='old')
!     read(10,*) Nn0
!     allocate(point0(1:Nn0,1:3))
!     allocate(color00(1:Nn0))
!     do i=1,Nn0
!         read(10,*) dummy0, point0(i,1), point0(i,2), point0(i,3), color00(i)
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.ele',status='old')
!     read(10,*) Nee
!     allocate(ele(1:Nee,1:Nlocal))
!     do i=1,Nee
!     read(10,*) dummy0,g01,g02,g03,g04
!     ele(i,1)=g01+1
!     ele(i,2)=g02+1
!     ele(i,3)=g03+1
!     ele(i,4)=g04+1
!     end do
!     close(10)


!     open(10,file=trim(name)//'.face',status='old')
!     read (10,*) Nf0
!     allocate(face0(1:Nf0,1:3))
!     do i=1,Nf0
!         read(10,*) dummy0,face1,face2,face3
!         face0(i,1)=face1+1
!         face0(i,2)=face2+1
!         face0(i,3)=face3+1
!     enddo
!     close(10)



!     x_min = minval(point0(:,1))
!     x_max = maxval(point0(:,1))
!     y_min = minval(point0(:,2))
!     y_max = maxval(point0(:,2))
!     z_min = minval(point0(:,3))
!     z_max = maxval(point0(:,3))

!     ! allocate(color0(1:Nn0))
!     ! color0=0


    
!     ! do i=1,Nn0
!     !     if ((abs(point0(i,1)-x_min)<1.0d-5).or.(abs(point0(i,1)-x_max)<1.0d-5).or.(abs(point0(i,2)-y_min)<1.0d-5).or.&
!     !         (abs(point0(i,2)-y_max)<1.0d-5).or.(abs(point0(i,3)-z_min)<1.0d-5).or.(abs(point0(i,3)-z_max)<1.0d-5)) then
!     !         color0(i)=111
!     !     else if (color00(i)==1) then
!     !         color0(i)=1
!     !     end if
!     ! enddo



!     ! open(10,file='trans-polyacetylene_unitcell.1_new.edge',status='old')
!     ! read (10,*) Ng0_pbc
!     ! allocate(edge0_pbc(1:Ng0_pbc,1:2))
!     ! do i=1,Ng0_pbc
!     !     read(10,*) dummy0,edge1,edge2
!     !     edge0_pbc(i,1)=edge1+1
!     !     edge0_pbc(i,2)=edge2+1
!     ! enddo
!     ! close(10)

!     ! open(10,file='trans-polyacetylene_unitcell.1_new.ele',status='old')
!     ! read(10,*) Ne_pbc
!     ! allocate(ele_pbc(1:Ne_pbc,1:Nlocal))
!     ! do i=1,Ne_pbc
!     ! read(10,*) dummy0,g01,g02,g03,g04
!     ! ele_pbc(i,1)=g01+1
!     ! ele_pbc(i,2)=g02+1
!     ! ele_pbc(i,3)=g03+1
!     ! ele_pbc(i,4)=g04+1
!     ! end do
!     ! close(10)


!     ! open(10,file='trans-polyacetylene_unitcell.1_new.node',status='old')
!     ! read(10,*) Nn0_pbc
!     ! allocate(point0_pbc(1:Nn0_pbc,1:3))
!     ! ! allocate(color00(1:Nn0))
!     ! do i=1,Nn0_pbc
!     !     read(10,*) dummy0, point0_pbc(i,1), point0_pbc(i,2), point0_pbc(i,3)!, color00(i)
!     ! enddo
!     ! close(10)





!     if (dgr_fem=='p2') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p2 !!!!!!!!!!!!!!!!!!!! !!! Could be accelerated by MPI or CUDA
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  
!       allocate(pointe0(1:Ng0,1:3))
!       allocate(colore0(1:Ng0))
!       ! allocate(colore_face(1:Ng))
  
  
!       colore0(:)=0
!       ! colore_face0(:)=0
  

!       do i=1,Ng0
!           pointe0(i,1)=(point0(edge0(i,1),1)+point0(edge0(i,2),1))/2.0d0
!           pointe0(i,2)=(point0(edge0(i,1),2)+point0(edge0(i,2),2))/2.0d0
!           pointe0(i,3)=(point0(edge0(i,1),3)+point0(edge0(i,2),3))/2.0d0
  
!           ! if ((color0(edge0(i,1))==111).and.(color0(edge0(i,2))==111)) then

!           !     if ((abs(pointe0(i,1)-x_min)<1.0d-5).or.(abs(pointe0(i,1)-x_max)<1.0d-5).or.(abs(pointe0(i,2)-y_min)<1.0d-5).or.&
!           !         (abs(pointe0(i,2)-y_max)<1.0d-5).or.(abs(pointe0(i,3)-z_min)<1.0d-5).or.(abs(pointe0(i,3)-z_max)<1.0d-5)) then

!           !             colore0(i)=111

!           !     end if
          
!           ! else if ((color0(edge0(i,1))==1).and.(color0(edge0(i,2))==1)) then

!           !   colore0(i)=1

!           ! end if
      
!       enddo

  
!       Nnn=Nn0+Ng0
!       allocate(point(1:Nnn,1:3))
!       allocate(color(1:Nnn))
!       color=0
!       ! allocate(color0_face(1:Nn))

      

!       nb_perm=0
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           ! if (color0(i)==111) then
!           !     color(i)=111
              
!           ! else if (color0(i)==1) then
!           !     color(i)=1
!           !     nb_perm=nb_perm+1
!           ! else
!           !     color(i)=0
!           ! end if
!           ! ! color(i)=color0(i)
!           ! !color0_face(i)=color_face(i)
!       enddo

!       do i=1,Ng0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           ! if (colore0(i)==111) then
!           !     color(i+Nn0)=111
              
!           ! else if (colore0(i)==1) then
!           !     color(i+Nn0)=1
!           !     nb_perm=nb_perm+1
!           ! else
!           !     color(i+Nn0)=0
!           ! end if
!           ! ! color(i+Nn0)=colore0(i)
!           ! !color0_face(i+Nn)=colore_face(i)
!       enddo

!       allocate(pointex(1:Nee,1:6))
!       allocate(pointey(1:Nee,1:6))
!       allocate(pointez(1:Nee,1:6))

!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,2)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,2)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,3)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,3)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,3)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,4)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,4)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,4)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,5)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,5)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,5)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,6)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))

!       ii=0
!       do i=1,Nee
!         do l=1,6
!             do k=1,Ng0
!                 if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-5).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-5)&
!                                         .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-5)) then
!                     ele(i,l+4)=k+Nn0
!                     ii=ii+1
!                 endif
!             enddo
!         enddo
!       enddo

!       if (ii/=Nee*6) then
!         print *,'fail to build p2 elements'
!         stop
!       end if

!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)

  
!       ! do i=1,Ne
!       !     do k=1,Ng0
!       !         if (comp((/ele(i,1),ele(i,2)/),edge0(k,:))==2) then
!       !             ele(i,5)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,6)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,7)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,8)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,9)=Nn0+k
!       !         else if (comp((/ele(i,3),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,10)=Nn0+k
!       !         endif
!       !     enddo
!       ! enddo

!       ! allocate(color_element(Ne))
!       ! color_element=0
!       ! do i=1,Ne
!       !   if ((color(ele(i,1))==1).and.(color(ele(i,2))==1).and.(color(ele(i,3))==1).and.(color(ele(i,4))==1)) then
!       !     color_element(i)=1
!       !   end if
!       ! enddo


!       ! Nnn=nb_perm

!       ! allocate(perm(Nn))
!       ! perm(:)=0
!       ! j=0
!       ! do i=1,Nn
!       !   if (color(i)==1) then
!       !     j=j+1
!       !     perm(j)=i
!       !   end if
!       ! enddo

!       ! allocate(temp_perm(Nn))
!       ! temp_perm(:)=0
!       ! do i=1,Nnn
!       !   temp_perm(perm(i))=1
!       ! enddo

!       ! j=0
!       ! do i=1,Nn
!       !   if (temp_perm(i)==0) then
!       !     j=j+1
!       !     perm(Nnn+j)=i
!       !   end if
!       ! enddo


!       ! point(:,:) = point(perm(:),:)  !!!! Amazing Fortran!!
!       ! color(:)   = color(perm(:))

!       ! allocate(invperm(Nn))
!       ! invperm(:)=0
!       ! do i=1,Nn
!       !   invperm(perm(i))=i
!       ! enddo


!       ! do i=1,Ne
!       !   do ii=1,Nlocal
!       !     ele(i,ii)=invperm(ele(i,ii))
!       !   enddo
!       ! enddo


!       ! deallocate(perm)
!       ! deallocate(temp_perm)
!       ! deallocate(invperm)

!       ! allocate(BC(0))
!       ! Nbc=0
!       ! do i=1,Nn
!       !   if (color(i)==111) then
!       !     BC=[BC,(/i/)]
!       !     Nbc=Nbc+1
!       !   end if
!       ! enddo


!     else if (dgr_fem=='p3') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p3 !!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
!       ! allocate(pointe(1:(Ng*2+Nf),1:3))
!       allocate(pointe0(1:(Ng0*2+Nf0),1:3))
!       allocate(colore0(1:(Ng0*2+Nf0)))
!       ! allocate(colore_face(1:Ng))
  
!       colore0(:)=0
  
!       do i=0,Ng0*2-1,2
!           pointe0(i+1,1)=point0(edge0(i/2+1,1),1)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+1,2)=point0(edge0(i/2+1,1),2)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+1,3)=point0(edge0(i/2+1,1),3)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
!           pointe0(i+2,1)=point0(edge0(i/2+1,1),1)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+2,2)=point0(edge0(i/2+1,1),2)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+2,3)=point0(edge0(i/2+1,1),3)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
  
!         ! if ((color0(edge0(i/2+1,1))==111).and.(color0(edge0(i/2+1,2))==111)) then

!         !     if ((abs(pointe0(i+1,1)-x_min)<1.0d-5).or.(abs(pointe0(i+1,1)-x_max)<1.0d-5).or.(abs(pointe0(i+1,2)-y_min)<1.0d-5).or.&
!         !         (abs(pointe0(i+1,2)-y_max)<1.0d-5).or.(abs(pointe0(i+1,3)-z_min)<1.0d-5).or.(abs(pointe0(i+1,3)-z_max)<1.0d-5)) then
!         !             colore0(i+1)=111

!         !     end if
!         !     if ((abs(pointe0(i+2,1)-x_min)<1.0d-5).or.(abs(pointe0(i+2,1)-x_max)<1.0d-5).or.(abs(pointe0(i+2,2)-y_min)<1.0d-5).or.&
!         !         (abs(pointe0(i+2,2)-y_max)<1.0d-5).or.(abs(pointe0(i+2,3)-z_min)<1.0d-5).or.(abs(pointe0(i+2,3)-z_max)<1.0d-5)) then
!         !             colore0(i+2)=111

!         !     end if

!         ! else if ((color0(edge0(i/2+1,1))==1).and.(color0(edge0(i/2+1,2))==1)) then

!         !     ! if ((abs(pointe0(i+1,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+1,1)-1.227498d0)<1.0d-5)) then

!         !         colore0(i+1)=1

!         !     ! else if ((abs(pointe0(i+2,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(i+2,1)-1.227498d0)<1.0d-5)) then
              
!         !         colore0(i+2)=1

!         !     ! end if

!         ! end if
!       enddo
  
!       do i=1,Nf0
!           pointe0(2*Ng0+i,1)=1.0d0/3.0d0*(point0(face0(i,1),1)+point0(face0(i,2),1)+point0(face0(i,3),1))
!           pointe0(2*Ng0+i,2)=1.0d0/3.0d0*(point0(face0(i,1),2)+point0(face0(i,2),2)+point0(face0(i,3),2))
!           pointe0(2*Ng0+i,3)=1.0d0/3.0d0*(point0(face0(i,1),3)+point0(face0(i,2),3)+point0(face0(i,3),3))
  
!           ! if ((color0(face0(i,1))==111).and.(color0(face0(i,2))==111).and.(color0(face0(i,3))==111)) then
!           !     if ((abs(pointe0(2*Ng0+i,1)-x_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-x_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,2)-y_min)<1.0d-5).or.&
!           !         (abs(pointe0(2*Ng0+i,2)-y_max)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_min)<1.0d-5).or.(abs(pointe0(2*Ng0+i,3)-z_max)<1.0d-5)) then
  
!           !         colore0(i+Ng0*2)=111

  
!           !     end if
!           ! else if ((color0(face0(i,1))==1).and.(color0(face0(i,2))==1).and.(color0(face0(i,3))==1)) then

!           !     ! if ((abs(pointe0(2*Ng0+i,1)+1.227498d0)<1.0d-5).or.(abs(pointe0(2*Ng0+i,1)-1.227498d0)<1.0d-5)) then

!           !         colore0(i+Ng0*2)=1

!           !     ! end if
!           ! end if
  
!       enddo
  
!       Nnn=Nn0+Ng0*2+Nf0
!       allocate(point(1:Nnn,1:3))
!       allocate(color(1:Nnn))
!       color=0
!       ! allocate(color0_face(1:Nn))

!       ! nb_perm=0
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           ! if (color0(i)==111) then
!           !     color(i)=111
!           ! else if (color0(i)==1) then
!           !     color(i)=1
!           !     nb_perm=nb_perm+1
!           ! else
!           !     color(i)=0
!           ! end if
!           ! ! color(i)=color0(i)
!           ! !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0*2+Nf0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           ! if (colore0(i)==111) then
!           !     color(i+Nn0)=111
!           ! else if (colore0(i)==1) then
!           !     color(i+Nn0)=1
!           !     nb_perm=nb_perm+1
!           ! else
!           !     color(i+Nn0)=0
!           ! end if
!           ! ! color(i+Nn0)=colore0(i)
!           ! !color0_face(i+Nn)=colore_face(i)
!       enddo
  
  
!       allocate(pointex(1:Nee,1:12))
!       allocate(pointey(1:Nee,1:12))
!       allocate(pointez(1:Nee,1:12))
  
!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,2)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,2)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,3)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,3)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,3)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,4)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,4)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,4)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,5)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,5)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,5)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,6)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,7)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,7)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,7)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,8)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,8)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,8)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,9)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,9)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,9)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
  
!       pointex(:,10)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,10)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,10)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,11)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,11)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,11)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
!       pointex(:,12)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,12)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,12)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
  
  
  
!       ii=0
!       do i=1,Nee
!           do l=1,12
!               do k=1,2*Ng0
!                   if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
!                                           .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
!                       ele(i,l+4)=k+Nn0
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Nee*12) then
!         print *,'fail to build p2 elements at edge points'
!         stop
!       end if
  
  
  
  
  
!       allocate(pointfx(1:Nee,1:4))
!       allocate(pointfy(1:Nee,1:4))
!       allocate(pointfz(1:Nee,1:4))
  
  
!       pointfx(:,1)=1.0d0/3.0d0*(point0(ele(:,2),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,1)=1.0d0/3.0d0*(point0(ele(:,2),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,1)=1.0d0/3.0d0*(point0(ele(:,2),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,2)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,2)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,2)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,3)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,4),1))
!       pointfy(:,3)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,4),2))
!       pointfz(:,3)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,4),3))
!       pointfx(:,4)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,3),1))
!       pointfy(:,4)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,3),2))
!       pointfz(:,4)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,3),3))
  
  
!       ! allocate(node(1:Ne,1:4))
  
!       ii=0
!       do i=1,Nee
!           do l=1,4
!               do k=1,Nf0
!                   if ((abs(pointfx(i,l)-point(k+Nn0+Ng0*2,1))<1.0d-6).and.(abs(pointfy(i,l)-point(k+Nn0+Ng0*2,2))<1.0d-6)&
!                                           .and.(abs(pointfz(i,l)-point(k+Nn0+Ng0*2,3))<1.0d-6)) then
!                       ele(i,l+16)=k+Nn0+Ng0*2
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Nee*4) then
!         print *,'fail to build p2 elements at face points'
!         stop
!       end if
  
!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
!       deallocate(pointfx)
!       deallocate(pointfy)
!       deallocate(pointfz)


!       ! allocate(color_element(Ne))
!       ! color_element=0
!       ! do i=1,Ne
!       !   if ((color(ele(i,1))==1).and.(color(ele(i,2))==1).and.(color(ele(i,3))==1).and.(color(ele(i,4))==1)) then
!       !     color_element(i)=1
!       !   end if
!       ! enddo


!       ! Nnn=nb_perm

!       ! allocate(perm(Nn))
!       ! perm(:)=0
!       ! j=0
!       ! do i=1,Nn
!       !   if (color(i)==1) then
!       !     j=j+1
!       !     perm(j)=i
!       !   end if
!       ! enddo

!       ! allocate(temp_perm(Nn))
!       ! temp_perm(:)=0
!       ! do i=1,Nnn
!       !   temp_perm(perm(i))=1
!       ! enddo

!       ! j=0
!       ! do i=1,Nn
!       !   if (temp_perm(i)==0) then
!       !     j=j+1
!       !     perm(Nnn+j)=i
!       !   end if
!       ! enddo

!       ! point(:,:) = point(perm(:),:)
!       ! color(:)   = color(perm(:))


!       ! allocate(invperm(Nn))
!       ! invperm(:)=0
!       ! do i=1,Nn
!       !   invperm(perm(i))=i
!       ! enddo


!       ! do i=1,Ne
!       !   do ii=1,Nlocal
!       !     ele(i,ii)=invperm(ele(i,ii))
!       !   enddo
!       ! enddo

!       ! deallocate(perm)
!       ! deallocate(temp_perm)
!       ! deallocate(invperm)

!       ! allocate(BC(0))
!       ! Nbc=0
!       ! do i=1,Nn
!       !   if (color(i)==111) then
!       !     BC=[BC,(/i/)]
!       !     Nbc=Nbc+1
!       !   end if
!       ! enddo

  
      
!       end if !!! end p2/p3 selection


!       ! deallocate(edge0)
!       ! deallocate(point0)
!       ! deallocate(color0)
!       ! deallocate(face0)
!       ! deallocate(pointe0)
!       ! deallocate(colore0)
      

!       ! deallocate(i,ii,j,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!       ! deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
!       ! deallocate(nb_perm)


!   end subroutine set_higher_degree_polynomials_2_2




!   subroutine set_periodic_boundary_mesh(Nn,Nnn,Ne,Nlocal,p,e,e_prime,e_prime2,color,color2,Nbc,BC,Nbc2,BC2,Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee)
!     integer,intent(in) :: Nn,Nnn,Ne,Nlocal
!     integer,intent(inout) :: Nnn_prime,Nee,Nnn_vertex,Nnn_edge,Nnn_face
!     double precision,dimension(:,:),intent(inout) :: p
!     integer,dimension(:,:),intent(inout) :: e
!     integer,dimension(:,:),allocatable,intent(inout) :: e_prime,e_prime2
!     integer,dimension(:),intent(inout) :: color
!     integer,dimension(:),allocatable,intent(inout) :: color2
!     integer,intent(inout) :: Nbc,Nbc2
!     integer,dimension(:),allocatable,intent(inout) :: BC,BC2

!     integer,allocatable :: i,j,k,l
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:),allocatable :: face5,face6,f5_temp,f6_temp

!     integer,dimension(:),allocatable :: perm,temp_perm,invperm
!     double precision,dimension(:,:),allocatable :: point_temp
!     integer,dimension(:),allocatable :: color_temp

!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)

!     x_min = minval(p(1:Nnn,1))
!     x_max = maxval(p(1:Nnn,1))
!     y_min = minval(p(1:Nnn,2))
!     y_max = maxval(p(1:Nnn,2))
!     z_min = minval(p(1:Nnn,3))
!     z_max = maxval(p(1:Nnn,3))

!     allocate(i,j,k,l)
!     allocate(face5(0),face6(0))

!     do i=1,Nnn
!       if (abs(p(i,1)-x_min)<1.0d-4) then
!         face5=[face5,(/i/)]
!       else if (abs(p(i,1)-x_max)<1.0d-4) then
!         face6=[face6,(/i/)]
!       end if
!     enddo

!     allocate(f5_temp(size(face5)),f6_temp(size(face5)))

!     do i=1,size(face5)
!       do j=1,size(face6)
!         if ((abs(p(face5(i),2)-p(face6(j),2))<1.0d-5).and.(abs(p(face5(i),3)-p(face6(j),3))<1.0d-5)) then
!           f5_temp(i)=face5(i)
!           f6_temp(i)=face6(j)
!         end if
!       enddo
!     enddo

!     do i=1,size(face5)
!       face5(i)=f5_temp(i)
!       face6(i)=f6_temp(i)
!     enddo

!     Nnn_prime = Nnn-size(face5)



!     !!!! permute points

!     allocate(perm(Nn))
!     perm=0
!     do i=1,size(face5)
!       perm(i)=face5(i)
!     enddo

!     do i=1,size(face6)
!       perm(Nnn-size(face6)+i)=face6(i)
!     enddo

!     allocate(temp_perm(Nn))
!     temp_perm=0
!     do i=1,size(face5)
!       if ((perm(i)>Nn).or.(perm(i)<1)) print *,i,perm(i)
!       temp_perm(perm(i))=1
!     enddo

!     do i=1,size(face6)
!       temp_perm(perm(Nnn-size(face6)+i))=1
!     enddo

!     j=0
!     do i=1,Nnn
!       if (temp_perm(i)==0) then
!         j=j+1
!         perm(size(face5)+j)=i
!       end if
!     enddo
!     do i=Nnn+1,Nn
!       perm(i)=i
!     enddo

!     Nnn_vertex=0
!     Nnn_edge=0
!     Nnn_face=size(face5)

!     p(:,:)  = p(perm(:),:)   !!!! Amazing Fortran!!
!     color(:)= color(perm(:))


!     allocate(invperm(Nn))
!     invperm=0
!     do i=1,Nn
!       invperm(perm(i))=i
!     enddo

!     do i=1,Ne
!       do j=1,Nlocal
!         e(i,j)=invperm(e(i,j))
!       enddo
!     enddo

!     deallocate(BC)
!     allocate(BC(0))
!     ! Nbc=0
!     do i=1,Nn
!       if (color(i)==111) then
!         BC=[BC,(/i/)]
!         ! Nbc=Nbc+1
!       end if
!     enddo

    
!     !!!! permute elements

!     deallocate(perm,temp_perm)
!     allocate(perm(Ne))
!     j=0
!     do i=1,Ne
!       if (color_element(i)==1) then
!         j=j+1
!         perm(j)=i
!       end if
!     enddo

!     Nee=j

!     allocate(temp_perm(Ne))
!     temp_perm=0
!     do i=1,Nee
!       temp_perm(perm(i))=1
!     enddo

!     j=0
!     do i=1,Ne
!       if (temp_perm(i)==0) then
!         j=j+1
!         perm(Nee+j)=i
!       end if
!     enddo

!     e(:,:)=e(perm(:),:)


!     !!!! replace each boundary point with paired one N <- N'

!     allocate(e_prime(Ne,Nlocal))
!     e_prime=e
!     do i=1,Ne
!       do j=1,Nlocal
!         if ((e(i,j)>Nnn_prime).and.(e(i,j)<Nnn+1)) then
!           e_prime(i,j)=e(i,j)-Nnn_prime
!         end if
!       enddo
!     enddo

!     !!!! replace each boundary point with paired one N' <- N

!     allocate(e_prime2(Ne,Nlocal))
!     e_prime2=e
!     do i=1,Ne
!       do j=1,Nlocal
!         if (e(i,j)<=Nnn-Nnn_prime) then
!           e_prime2(i,j)=e(i,j)+Nnn_prime
!         end if
!       enddo
!     enddo



!     !!!!!! mark BC nodes of the unitcell for solving Poisson equation later
!     allocate(color2(Nnn))
!     color2=0

!     do i=1,Nnn
!         if ((abs(p(i,1)-x_min)<1.0d-5).or.(abs(p(i,1)-x_max)<1.0d-5).or.(abs(p(i,2)-y_min)<1.0d-5).or.&
!             (abs(p(i,2)-y_max)<1.0d-5).or.(abs(p(i,3)-z_min)<1.0d-5).or.(abs(p(i,3)-z_max)<1.0d-5)) then
!             color2(i)=111
!         ! else if (color00(i)==1) then
!         !     color0(i)=1
!         end if
!     enddo


!     allocate(BC2(0))
!     Nbc2=0
!     do i=1,Nnn
!       if (color2(i)==111) then
!         BC2=[BC2,(/i/)]
!         Nbc2=Nbc2+1
!       end if
!     enddo



!     deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
!     deallocate(i,j,k,l)
!     deallocate(face5,face6,f5_temp,f6_temp)
!     deallocate(perm,temp_perm,invperm)


!   end subroutine set_periodic_boundary_mesh



!   subroutine set_periodic_boundary_mesh_2D_hexagonal(Nn,Nnn,Ne,Nlocal,p,e,e_prime,e_prime2,color,color2,Nbc,BC,Nbc2,BC2,Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee)
!     integer,intent(in) :: Nn,Nnn,Ne,Nlocal
!     integer,intent(inout) :: Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee
!     double precision,dimension(:,:),intent(inout) :: p
!     integer,dimension(:,:),intent(inout) :: e
!     integer,dimension(:,:),allocatable,intent(inout) :: e_prime,e_prime2
!     integer,dimension(:),intent(inout) :: color
!     integer,dimension(:),allocatable,intent(inout) :: color2
!     integer,intent(inout) :: Nbc,Nbc2
!     integer,dimension(:),allocatable,intent(inout) :: BC,BC2

!     integer,allocatable :: i,j,k,l
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:),allocatable :: face1,face2,face3,face4,face1_temp,face2_temp,face3_temp,face4_temp
!     integer,dimension(:),allocatable :: edge1,edge2,edge3,edge4,edge1_temp,edge2_temp,edge3_temp,edge4_temp

!     integer,dimension(:),allocatable :: perm,temp_perm,invperm
!     double precision,dimension(:,:),allocatable :: point_temp
!     integer,dimension(:),allocatable :: color_temp

!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)

!     x_min = minval(p(1:Nnn,1))
!     x_max = maxval(p(1:Nnn,1))
!     y_min = minval(p(1:Nnn,2))
!     y_max = maxval(p(1:Nnn,2))
!     z_min = minval(p(1:Nnn,3))
!     z_max = maxval(p(1:Nnn,3))

!     allocate(i,j,k,l)
!     allocate(edge1(0),edge2(0),edge3(0),edge4(0))
!     do i=1,Nnn
!       if (abs(p(i,1)-x_min)<1.0d-4) then
!         edge1=[edge1,(/i/)]
!       else if (abs(p(i,2)-y_max)<1.0d-4) then
!         edge2=[edge2,(/i/)]
!       else if (abs(p(i,1)-x_max)<1.0d-4) then
!         edge3=[edge3,(/i/)]
!       else if (abs(p(i,2)-y_min)<1.0d-4) then
!         edge4=[edge4,(/i/)]
!       end if
!     enddo

!     ! print *,size(edge1),size(edge2),size(edge3),size(edge4)

!     if ((size(edge1)/=size(edge2)).or.(size(edge1)/=size(edge3)).or.(size(edge1)/=size(edge4))) then
!       print *,'** numbers of edge points are not the same. Please check the mesh.'
!       stop
!     end if

!     allocate(edge1_temp(size(edge1)),edge2_temp(size(edge2)),edge3_temp(size(edge3)),edge4_temp(size(edge4)))

!     do i=1,size(edge1)
!       do j=1,size(edge2)
!         if ((abs(p(edge1(i),3)-p(edge2(j),3))<1.0d-5)) then
!           edge1_temp(i)=edge1(i)
!           edge2_temp(i)=edge2(j)
!         end if
!       enddo
!       do j=1,size(edge3)
!         if ((abs(p(edge1(i),3)-p(edge3(j),3))<1.0d-5)) then
!           edge1_temp(i)=edge1(i)
!           edge3_temp(i)=edge3(j)
!         end if
!       enddo
!       do j=1,size(edge4)
!         if ((abs(p(edge1(i),3)-p(edge4(j),3))<1.0d-5)) then
!           edge1_temp(i)=edge1(i)
!           edge4_temp(i)=edge4(j)
!         end if
!       enddo
!     enddo

!     do i=1,size(edge1)
!       edge1(i)=edge1_temp(i)
!       edge2(i)=edge2_temp(i)
!       edge3(i)=edge3_temp(i)
!       edge4(i)=edge4_temp(i)
!     enddo

!     ! do i=1,size(edge1)
!     !   print *,p(edge1(i),3),p(edge2(i),3),p(edge3(i),3),p(edge4(i),3)
!     ! enddo

!     allocate(face1(0),face2(0),face3(0),face4(0))
!     do i=1,Nnn
!       if ((abs((p(i,1)-x_min)/(p(edge4(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_min-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
!           face1=[face1,(/i/)]
!       else if ((abs((p(i,1)-x_min)/(p(edge2(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_max-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
!           face2=[face2,(/i/)]
!       else if ((abs((p(i,1)-p(edge2(1),1))/(x_max-p(edge2(1),1))-(p(i,2)-y_max)/(p(edge3(1),2)-y_max))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
!           face3=[face3,(/i/)]
!       else if ((abs((p(i,1)-p(edge4(1),1))/(x_max-p(edge4(1),1))-(p(i,2)-y_min)/(p(edge3(1),2)-y_min))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
!           face4=[face4,(/i/)]
!       end if
!     enddo

!     ! print *,size(face1),size(face2),size(face3),size(face4)


!     allocate(face1_temp(size(face1)),face2_temp(size(face1)),face3_temp(size(face1)),face4_temp(size(face1)))

!     do i=1,size(face1)
!       do j=1,size(face3)
!         if ((abs(p(face1(i),3)-p(face3(j),3))<1.0d-5).and.(abs((p(face3(j),1)-p(face1(i),1))-(x_max-x_min)/2.0d0)<1.0d-5)&
!         .and.(abs((p(face3(j),2)-p(face1(i),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
!           face1_temp(i)=face1(i)
!           face3_temp(i)=face3(j)
!         end if
!       enddo
!     enddo

!     do i=1,size(face2)
!       do j=1,size(face4)
!         if ((abs(p(face2(i),3)-p(face4(j),3))<1.0d-5).and.(abs(p(face4(j),1)-p(face2(i),1)-(x_max-x_min)/2.0d0)<1.0d-5)&
!         .and.(abs((p(face2(i),2)-p(face4(j),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
!           face2_temp(i)=face2(i)
!           face4_temp(i)=face4(j)
!         end if
!       enddo
!     enddo


!     do i=1,size(face1)
!       face1(i)=face1_temp(i)
!       face3(i)=face3_temp(i)
!     enddo

!     do i=1,size(face2)
!       face2(i)=face2_temp(i)
!       face4(i)=face4_temp(i)
!     enddo

!     ! do i=1,size(face1)
!     !   print '(4F7.3)',p(face1(i),3),p(face2(i),3),p(face3(i),3),p(face4(i),3)
!     ! enddo

!     Nnn_prime = Nnn-size(edge2)-size(edge3)-size(edge4)-size(face3)-size(face4)

!     ! print *,Nnn,Nnn_prime


!     !!!! permute points

!     allocate(perm(Nn))
!     perm=0
!     do i=1,size(edge1)
!       perm(i)=edge1(i)
!     enddo
!     do i=1,size(face1)
!       perm(size(edge1)+i)=face1(i)
!     enddo
!     do i=1,size(face2)
!       perm(size(edge1)+size(face1)+i)=face2(i)
!     enddo


!     do i=1,size(edge2)
!       perm(Nnn_prime+(i-1)*3+1)=edge2(i)
!       perm(Nnn_prime+(i-1)*3+2)=edge3(i)
!       perm(Nnn_prime+(i-1)*3+3)=edge4(i)
!     enddo
!     ! do i=1,size(edge3)
!     !   perm(Nnn_prime+size(edge2)+i)=edge3(i)
!     ! enddo
!     ! do i=1,size(edge4)
!     !   perm(Nnn_prime+size(edge2)+size(edge3)+i)=edge4(i)
!     ! enddo
!     do i=1,size(face3)
!       perm(Nnn_prime+size(edge2)*3+i)=face3(i)
!     enddo
!     do i=1,size(face4)
!       perm(Nnn_prime+size(edge2)*3+size(face3)+i)=face4(i)
!     enddo


!     allocate(temp_perm(Nn))
!     temp_perm=0
!     do i=1,size(edge1)+size(face1)+size(face2)
!       temp_perm(perm(i))=1
!     enddo

!     do i=1,size(edge2)*3+size(face3)+size(face4)
!       temp_perm(perm(Nnn_prime+i))=1
!     enddo


!     j=0
!     do i=1,Nnn
!       if (temp_perm(i)==0) then
!         j=j+1
!         perm(size(edge1)+size(face1)+size(face2)+j)=i
!       end if
!     enddo
!     do i=Nnn+1,Nn
!       perm(i)=i
!     enddo

!     Nnn_vertex=0
!     Nnn_edge=size(edge1)
!     Nnn_face=size(face1)+size(face2)

!     ! stop


!     ! ! allocate(i,j,k,l)
!     ! ! allocate(face5(0),face6(0))

!     ! ! do i=1,Nnn
!     ! !   if (abs(p(i,1)-x_min)<1.0d-4) then
!     ! !     face5=[face5,(/i/)]
!     ! !   else if (abs(p(i,1)-x_max)<1.0d-4) then
!     ! !     face6=[face6,(/i/)]
!     ! !   end if
!     ! ! enddo

!     ! ! allocate(f5_temp(size(face5)),f6_temp(size(face5)))

!     ! ! do i=1,size(face5)
!     ! !   do j=1,size(face6)
!     ! !     if ((abs(p(face5(i),2)-p(face6(j),2))<1.0d-5).and.(abs(p(face5(i),3)-p(face6(j),3))<1.0d-5)) then
!     ! !       f5_temp(i)=face5(i)
!     ! !       f6_temp(i)=face6(j)
!     ! !     end if
!     ! !   enddo
!     ! ! enddo

!     ! ! do i=1,size(face5)
!     ! !   face5(i)=f5_temp(i)
!     ! !   face6(i)=f6_temp(i)
!     ! ! enddo

!     ! ! Nnn_prime = Nnn-size(face5)



!     ! !!!! permute points

!     ! allocate(perm(Nn))
!     ! perm=0
!     ! do i=1,size(face5)
!     !   perm(i)=face5(i)
!     ! enddo

!     ! do i=1,size(face6)
!     !   perm(Nnn-size(face6)+i)=face6(i)
!     ! enddo

!     ! allocate(temp_perm(Nn))
!     ! temp_perm=0
!     ! do i=1,size(face5)
!     !   if ((perm(i)>Nn).or.(perm(i)<1)) print *,i,perm(i)
!     !   temp_perm(perm(i))=1
!     ! enddo

!     ! do i=1,size(face6)
!     !   temp_perm(perm(Nnn-size(face6)+i))=1
!     ! enddo

!     ! j=0
!     ! do i=1,Nnn
!     !   if (temp_perm(i)==0) then
!     !     j=j+1
!     !     perm(size(face5)+j)=i
!     !   end if
!     ! enddo
!     ! do i=Nnn+1,Nn
!     !   perm(i)=i
!     ! enddo





!     p(:,:)  = p(perm(:),:)   !!!! Amazing Fortran!!
!     color(:)= color(perm(:))


!     allocate(invperm(Nn))
!     invperm=0
!     do i=1,Nn
!       invperm(perm(i))=i
!     enddo

!     do i=1,Ne
!       do j=1,Nlocal
!         e(i,j)=invperm(e(i,j))
!       enddo
!     enddo

!     deallocate(BC)
!     allocate(BC(0))
!     ! Nbc=0
!     do i=1,Nn
!       if (color(i)==111) then
!         BC=[BC,(/i/)]
!         ! Nbc=Nbc+1
!       end if
!     enddo

    
!     !!!! permute elements

!     deallocate(perm,temp_perm)
!     allocate(perm(Ne))
!     j=0
!     do i=1,Ne
!       if (color_element(i)==1) then
!         j=j+1
!         perm(j)=i
!       end if
!     enddo

!     Nee=j

!     allocate(temp_perm(Ne))
!     temp_perm=0
!     do i=1,Nee
!       temp_perm(perm(i))=1
!     enddo

!     j=0
!     do i=1,Ne
!       if (temp_perm(i)==0) then
!         j=j+1
!         perm(Nee+j)=i
!       end if
!     enddo

!     e(:,:)=e(perm(:),:)


!     !!!! replace each boundary point with paired one N <- N'

!     allocate(e_prime(Ne,Nlocal))
!     e_prime=e
!     do i=1,Ne
!       do j=1,Nlocal
!         if ((e(i,j)>Nnn_prime).and.(e(i,j)<Nnn_prime+size(edge2)*3+1)) then
!           ! e_prime(i,j)=e(i,j)-Nnn_prime
!           e_prime(i,j)=(e(i,j)-Nnn_prime)/3+1
!         else if ((e(i,j)>Nnn_prime+size(edge2)*3).and.(e(i,j)<Nnn+1)) then
!           e_prime(i,j)=e(i,j)-Nnn_prime-size(edge2)*2
!         end if
!       enddo
!     enddo

!     ! !!!! replace each boundary point with paired one N' <- N

!     ! allocate(e_prime2(Ne,Nlocal))
!     ! e_prime2=e
!     ! do i=1,Ne
!     !   do j=1,Nlocal
!     !     if (e(i,j)<=Nnn-Nnn_prime) then
!     !       e_prime2(i,j)=e(i,j)+Nnn_prime
!     !     end if
!     !   enddo
!     ! enddo



!     !!!!!! mark BC nodes of the unitcell for solving Poisson equation later
!     allocate(color2(Nnn))
!     color2=0

!     do i=1,size(edge1)+size(face1)+size(face2)
!         ! if ((abs(p(i,1)-x_min)<1.0d-5).or.(abs(p(i,1)-x_max)<1.0d-5).or.(abs(p(i,2)-y_min)<1.0d-5).or.&
!         !     (abs(p(i,2)-y_max)<1.0d-5).or.(abs(p(i,3)-z_min)<1.0d-5).or.(abs(p(i,3)-z_max)<1.0d-5)) then
!             color2(i)=111
!         ! else if (color00(i)==1) then
!         !     color0(i)=1
!         ! end if
!     enddo
!     do i=Nnn_prime+1,Nnn
!       color2(i)=111
!     enddo


!     allocate(BC2(0))
!     Nbc2=0
!     do i=1,Nnn
!       if (color2(i)==111) then
!         BC2=[BC2,(/i/)]
!         Nbc2=Nbc2+1
!       end if
!     enddo



!     deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
!     deallocate(i,j,k,l)
!     ! deallocate(face5,face6,f5_temp,f6_temp)
!     deallocate(perm,temp_perm,invperm)


!   end subroutine set_periodic_boundary_mesh_2D_hexagonal



!   subroutine set_periodic_boundary_mesh_3D_FCC(Nn,Nnn,Ne,Nlocal,p,e,e_prime,e_prime2,color,color2,Nbc,BC,Nbc2,BC2,Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee)
!     integer,intent(in) :: Nn,Nnn,Ne,Nlocal
!     integer,intent(inout) :: Nnn_prime,Nnn_vertex,Nnn_edge,Nnn_face,Nee
!     double precision,dimension(:,:),intent(inout) :: p
!     integer,dimension(:,:),intent(inout) :: e
!     integer,dimension(:,:),allocatable,intent(inout) :: e_prime,e_prime2
!     integer,dimension(:),intent(inout) :: color
!     integer,dimension(:),allocatable,intent(inout) :: color2
!     integer,intent(inout) :: Nbc,Nbc2
!     integer,dimension(:),allocatable,intent(inout) :: BC,BC2

!     integer,allocatable :: i,j,k,l,ii
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:),allocatable :: face1,face2,face3,face4,face5,face6,face1_temp,face2_temp,face3_temp,face4_temp,face5_temp,face6_temp
!     integer,dimension(:),allocatable :: edge1,edge2,edge3,edge4,edge5,edge6,edge7,edge8,edge9,edge10,edge11,edge12
!     integer,dimension(:),allocatable :: edge1_temp,edge2_temp,edge3_temp,edge4_temp!,edge5_temp,edge6_temp,edge7_temp,edge8_temp,edge9_temp,edge10_temp,edge11_temp,edge12_temp

!     integer,dimension(:),allocatable :: vertex1,vertex2,vertex3,vertex4,vertex5,vertex6,vertex7,vertex8

!     integer,dimension(:),allocatable :: perm,temp_perm,invperm
!     double precision,dimension(:,:),allocatable :: point_temp
!     integer,dimension(:),allocatable :: color_temp

!     double precision,dimension(3,3) :: R_mapping_reverse
!     double precision,dimension(:,:),allocatable :: p_prime

!     !!!! R_mapping is [[0.5,0.5,0.0],[0.5,0.0,0.5],[0.0,0.5,0.5]]
!     R_mapping_reverse(1,:)=(/1.0d0,1.0d0,-1.0d0/)
!     R_mapping_reverse(2,:)=(/1.0d0,-1.0d0,1.0d0/)
!     R_mapping_reverse(3,:)=(/-1.0d0,1.0d0,1.0d0/)

!     allocate(p_prime(Nnn,3))

!     call dgemm('N','N',Nnn,3,3,1.0d0,p,Nnn,R_mapping_reverse,3,0.0d0,p_prime,Nnn)

!     ! double precision :: lc

!     ! lc = 5.4687d0

!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)

!     x_min = minval(p_prime(1:Nnn,1))
!     x_max = maxval(p_prime(1:Nnn,1))
!     y_min = minval(p_prime(1:Nnn,2))
!     y_max = maxval(p_prime(1:Nnn,2))
!     z_min = minval(p_prime(1:Nnn,3))
!     z_max = maxval(p_prime(1:Nnn,3))

!     allocate(i,j,k,l)

!     ! print *,'toto'

!     ! allocate(color(Nnn))
!     do i=1,Nnn
!       if ((abs(p_prime(i,1)-x_min)<1.0d-4).or.(abs(p_prime(i,1)-x_max)<1.0d-4).or.(abs(p_prime(i,2)-y_min)<1.0d-4).or.(abs(p_prime(i,2)-y_max)<1.0d-4)&
!       .or.(abs(p_prime(i,3)-z_min)<1.0d-4).or.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
!         color(i)=111
!       end if
!     enddo

!     allocate(vertex1(0),vertex2(0),vertex3(0),vertex4(0),vertex5(0),vertex6(0),vertex7(0),vertex8(0))
!     ! l=0
!     ! do i=1,Nnn
!     !   if ((abs(p(i,1)-x_min)<1.0d-4).and.(abs(p(i,2)-y_min)<1.0d-4).and.(abs(p(i,3)-z_min)<1.0d-4)) then
!     !     vertex1=[vertex1,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1)-x_min)<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
!     !     vertex2=[vertex2,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2)-y_min)<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
!     !     vertex3=[vertex3,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3)-z_min)<1.0d-4)) then
!     !     vertex4=[vertex4,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1)-x_max)<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
!     !     vertex5=[vertex5,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2)-y_max)<1.0d-4).and.(abs(p(i,3))<1.0d-4)) then
!     !     vertex6=[vertex6,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1))<1.0d-4).and.(abs(p(i,2))<1.0d-4).and.(abs(p(i,3)-z_max)<1.0d-4)) then
!     !     vertex7=[vertex7,(/i/)]
!     !     ! l=l+1
!     !   else if ((abs(p(i,1)-x_max)<1.0d-4).and.(abs(p(i,2)-y_max)<1.0d-4).and.(abs(p(i,3)-z_max)<1.0d-4)) then
!     !     vertex8=[vertex8,(/i/)]
!     !     ! l=l+1
!     !   end if
!     ! enddo
!     ! l=0
!     do i=1,Nnn
!       if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
!         vertex1=[vertex1,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
!         vertex2=[vertex2,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
!         vertex3=[vertex3,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
!         vertex4=[vertex4,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4)) then
!         vertex5=[vertex5,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
!         vertex6=[vertex6,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
!         vertex7=[vertex7,(/i/)]
!         ! l=l+1
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4)) then
!         vertex8=[vertex8,(/i/)]
!         ! l=l+1
!       end if
!     enddo

!     ! print *,'toto'

!     ! print *,l

!     ! do i=1,size(vertex1)
!     !   print *,p_prime(vertex1(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex2)
!     !   print *,p_prime(vertex2(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex3)
!     !   print *,p_prime(vertex3(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex4)
!     !   print *,p_prime(vertex4(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex5)
!     !   print *,p_prime(vertex5(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex6)
!     !   print *,p_prime(vertex6(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex7)
!     !   print *,p_prime(vertex7(i),:)
!     ! enddo

!     ! print *,'==='

!     ! do i=1,size(vertex8)
!     !   print *,p_prime(vertex8(i),:)
!     ! enddo

!     ! stop





!     allocate(edge1(0),edge2(0),edge3(0),edge4(0),edge5(0),edge6(0),edge7(0),edge8(0),edge9(0),edge10(0),edge11(0),edge12(0))
!     do i=1,Nnn
!       if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
!         edge1=[edge1,(/i/)]
!       else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
!         edge2=[edge2,(/i/)]
!       else if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
!         edge3=[edge3,(/i/)]
!       else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4)) then
!         edge4=[edge4,(/i/)]
!       ! end if
!     ! enddo

!     ! do i=1,Nnn
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!         edge5=[edge5,(/i/)]
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!         edge6=[edge6,(/i/)]
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!         edge7=[edge7,(/i/)]
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!         edge8=[edge8,(/i/)]
!       ! end if
!     ! enddo

!     ! do i=1,Nnn
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!         edge9=[edge9,(/i/)]
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!         edge10=[edge10,(/i/)]
!       else if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!         edge11=[edge11,(/i/)]
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!         edge12=[edge12,(/i/)]
!       end if
!     enddo

!     ! print *,size(edge1),size(edge2),size(edge3),size(edge4),size(edge5),size(edge6),size(edge7),size(edge8),size(edge9),size(edge10),size(edge11),size(edge12)

!     ! stop


!     allocate(edge1_temp(size(edge1)),edge2_temp(size(edge2)),edge3_temp(size(edge3)),edge4_temp(size(edge4)))

!     ! ii=0
!     do i=1,size(edge1)
!       do j=1,size(edge2)
!         if ((abs(p_prime(edge1(i),1)-p_prime(edge2(j),1))<1.0d-4)) then
!           ! edge1_temp(i)=edge1(i)
!           edge2_temp(i)=edge2(j)
!           ! ii=ii+1
!         end if
!       enddo
!       do j=1,size(edge3)
!         if ((abs(p_prime(edge1(i),1)-p_prime(edge3(j),1))<1.0d-4)) then
!           ! edge1_temp(i)=edge1(i)
!           edge3_temp(i)=edge3(j)
!           ! ii=ii+1
!         end if
!       enddo
!       do j=1,size(edge4)
!         if ((abs(p_prime(edge1(i),1)-p_prime(edge4(j),1))<1.0d-4)) then
!           ! edge1_temp(i)=edge1(i)
!           edge4_temp(i)=edge4(j)
!           ! ii=ii+1
!         end if
!       enddo
!     enddo

!     ! print *,ii

!     ! stop

!     do i=1,size(edge1)
!       ! edge1(i)=edge1_temp(i)
!       edge2(i)=edge2_temp(i)
!       edge3(i)=edge3_temp(i)
!       edge4(i)=edge4_temp(i)
!     enddo

!     deallocate(edge1_temp,edge2_temp,edge3_temp,edge4_temp)
!     allocate(edge1_temp(size(edge5)),edge2_temp(size(edge6)),edge3_temp(size(edge7)),edge4_temp(size(edge8)))

!     do i=1,size(edge5)
!       do j=1,size(edge6)
!         if ((abs(p_prime(edge5(i),2)-p_prime(edge6(j),2))<1.0d-4)) then
!           ! edge1_temp(i)=edge5(i)
!           edge2_temp(i)=edge6(j)
!         end if
!       enddo
!       do j=1,size(edge7)
!         if ((abs(p_prime(edge5(i),2)-p_prime(edge7(j),2))<1.0d-4)) then
!           ! edge1_temp(i)=edge5(i)
!           edge3_temp(i)=edge7(j)
!         end if
!       enddo
!       do j=1,size(edge8)
!         if ((abs(p_prime(edge5(i),2)-p_prime(edge8(j),2))<1.0d-4)) then
!           ! edge1_temp(i)=edge5(i)
!           edge4_temp(i)=edge8(j)
!         end if
!       enddo
!     enddo

!     do i=1,size(edge5)
!       ! edge5(i)=edge1_temp(i)
!       edge6(i)=edge2_temp(i)
!       edge7(i)=edge3_temp(i)
!       edge8(i)=edge4_temp(i)
!     enddo

!     deallocate(edge1_temp,edge2_temp,edge3_temp,edge4_temp)
!     allocate(edge1_temp(size(edge9)),edge2_temp(size(edge10)),edge3_temp(size(edge11)),edge4_temp(size(edge12)))

!     do i=1,size(edge9)
!       do j=1,size(edge10)
!         if ((abs(p_prime(edge9(i),3)-p_prime(edge10(j),3))<1.0d-4)) then
!           ! edge1_temp(i)=edge9(i)
!           edge2_temp(i)=edge10(j)
!         end if
!       enddo
!       do j=1,size(edge11)
!         if ((abs(p_prime(edge9(i),3)-p_prime(edge11(j),3))<1.0d-4)) then
!           ! edge1_temp(i)=edge9(i)
!           edge3_temp(i)=edge11(j)
!         end if
!       enddo
!       do j=1,size(edge12)
!         if ((abs(p_prime(edge9(i),3)-p_prime(edge12(j),3))<1.0d-4)) then
!           ! edge1_temp(i)=edge9(i)
!           edge4_temp(i)=edge12(j)
!         end if
!       enddo
!     enddo

!     do i=1,size(edge9)
!       ! edge9(i)=edge1_temp(i)
!       edge10(i)=edge2_temp(i)
!       edge11(i)=edge3_temp(i)
!       edge12(i)=edge4_temp(i)
!     enddo

!     ! print *,'toto'



!     allocate(face1(0),face2(0),face3(0),face4(0),face5(0),face6(0))
!     do i=1,Nnn
!       if ((abs(p_prime(i,1)-x_min)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!           face1=[face1,(/i/)]
!       else if ((abs(p_prime(i,1)-x_max)<1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!           face2=[face2,(/i/)]
!         else if ((abs(p_prime(i,2)-y_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!           face3=[face3,(/i/)]
!         else if ((abs(p_prime(i,2)-y_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,3)-z_min)>1.0d-4).and.(abs(p_prime(i,3)-z_max)>1.0d-4)) then
!           face4=[face4,(/i/)]
!         else if ((abs(p_prime(i,3)-z_min)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!           face5=[face5,(/i/)]
!         else if ((abs(p_prime(i,3)-z_max)<1.0d-4).and.(abs(p_prime(i,1)-x_min)>1.0d-4).and.(abs(p_prime(i,1)-x_max)>1.0d-4).and.(abs(p_prime(i,2)-y_min)>1.0d-4).and.(abs(p_prime(i,2)-y_max)>1.0d-4)) then
!           face6=[face6,(/i/)]
!       end if
!     enddo

!     ! print *,size(face1),size(face2),size(face3),size(face4),size(face5),size(face6)

!     ! stop


!     allocate(face1_temp(size(face1)),face2_temp(size(face2)))
!     do i=1,size(face1)
!       do j=1,size(face2)
!         if ((abs(p_prime(face1(i),2)-p_prime(face2(j),2))<1.0d-4).and.(abs(p_prime(face1(i),3)-p_prime(face2(j),3))<1.0d-4)) then
!           ! face1_temp(i)=face1(i)
!           face2_temp(i)=face2(j)
!         end if
!       enddo
!     enddo
!     do i=1,size(face1)
!       ! face1(i)=face1_temp(i)
!       face2(i)=face2_temp(i)
!     enddo

!     deallocate(face1_temp,face2_temp)
!     allocate(face1_temp(size(face3)),face2_temp(size(face4)))
!     do i=1,size(face3)
!       do j=1,size(face4)
!         if ((abs(p_prime(face3(i),1)-p_prime(face4(j),1))<1.0d-4).and.(abs(p_prime(face3(i),3)-p_prime(face4(j),3))<1.0d-4)) then
!           ! face1_temp(i)=face3(i)
!           face2_temp(i)=face4(j)
!         end if
!       enddo
!     enddo
!     do i=1,size(face3)
!       ! face3(i)=face1_temp(i)
!       face4(i)=face2_temp(i)
!     enddo

!     deallocate(face1_temp,face2_temp)
!     allocate(face1_temp(size(face5)),face2_temp(size(face6)))
!     do i=1,size(face5)
!       do j=1,size(face6)
!         if ((abs(p_prime(face5(i),1)-p_prime(face6(j),1))<1.0d-4).and.(abs(p_prime(face5(i),2)-p_prime(face6(j),2))<1.0d-4)) then
!           ! face1_temp(i)=face5(i)
!           face2_temp(i)=face6(j)
!         end if
!       enddo
!     enddo
!     do i=1,size(face5)
!       ! face5(i)=face1_temp(i)
!       face6(i)=face2_temp(i)
!     enddo





!     Nnn_prime = Nnn-7-size(edge2)*3-size(edge6)*3-size(edge10)*3-size(face2)-size(face4)-size(face6)

!     ! print *,'toto'

!     ! print *,Nnn,Nnn_prime

!     ! stop

!     ! print *,size(edge1),size(edge2),size(edge3),size(edge4)

!     ! if ((size(edge1)/=size(edge2)).or.(size(edge1)/=size(edge3)).or.(size(edge1)/=size(edge4))) then
!     !   print *,'** numbers of edge points are not the same. Please check the mesh.'
!     !   stop
!     ! end if

!     ! allocate(edge1_temp(size(edge1)),edge2_temp(size(edge2)),edge3_temp(size(edge3)),edge4_temp(size(edge4)))

!     ! do i=1,size(edge1)
!     !   do j=1,size(edge2)
!     !     if ((abs(p(edge1(i),3)-p(edge2(j),3))<1.0d-5)) then
!     !       edge1_temp(i)=edge1(i)
!     !       edge2_temp(i)=edge2(j)
!     !     end if
!     !   enddo
!     !   do j=1,size(edge3)
!     !     if ((abs(p(edge1(i),3)-p(edge3(j),3))<1.0d-5)) then
!     !       edge1_temp(i)=edge1(i)
!     !       edge3_temp(i)=edge3(j)
!     !     end if
!     !   enddo
!     !   do j=1,size(edge4)
!     !     if ((abs(p(edge1(i),3)-p(edge4(j),3))<1.0d-5)) then
!     !       edge1_temp(i)=edge1(i)
!     !       edge4_temp(i)=edge4(j)
!     !     end if
!     !   enddo
!     ! enddo

!     ! do i=1,size(edge1)
!     !   edge1(i)=edge1_temp(i)
!     !   edge2(i)=edge2_temp(i)
!     !   edge3(i)=edge3_temp(i)
!     !   edge4(i)=edge4_temp(i)
!     ! enddo

!     ! do i=1,size(edge1)
!     !   print *,p(edge1(i),3),p(edge2(i),3),p(edge3(i),3),p(edge4(i),3)
!     ! enddo

!     ! allocate(face1(0),face2(0),face3(0),face4(0))
!     ! do i=1,Nnn
!     !   if ((abs((p(i,1)-x_min)/(p(edge4(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_min-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
!     !       face1=[face1,(/i/)]
!     !   else if ((abs((p(i,1)-x_min)/(p(edge2(1),1)-x_min)-(p(i,2)-p(edge1(1),2))/(y_max-x_min))<1.0d-4).and.(abs(p(i,1)-x_min)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
!     !       face2=[face2,(/i/)]
!     !   else if ((abs((p(i,1)-p(edge2(1),1))/(x_max-p(edge2(1),1))-(p(i,2)-y_max)/(p(edge3(1),2)-y_max))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_max)>1.0d-4)) then
!     !       face3=[face3,(/i/)]
!     !   else if ((abs((p(i,1)-p(edge4(1),1))/(x_max-p(edge4(1),1))-(p(i,2)-y_min)/(p(edge3(1),2)-y_min))<1.0d-4).and.(abs(p(i,1)-x_max)>1.0d-4).and.(abs(p(i,2)-y_min)>1.0d-4)) then
!     !       face4=[face4,(/i/)]
!     !   end if
!     ! enddo

!     ! ! print *,size(face1),size(face2),size(face3),size(face4)


!     ! allocate(face1_temp(size(face1)),face2_temp(size(face1)),face3_temp(size(face1)),face4_temp(size(face1)))

!     ! do i=1,size(face1)
!     !   do j=1,size(face3)
!     !     if ((abs(p(face1(i),3)-p(face3(j),3))<1.0d-5).and.(abs((p(face3(j),1)-p(face1(i),1))-(x_max-x_min)/2.0d0)<1.0d-5)&
!     !     .and.(abs((p(face3(j),2)-p(face1(i),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
!     !       face1_temp(i)=face1(i)
!     !       face3_temp(i)=face3(j)
!     !     end if
!     !   enddo
!     ! enddo

!     ! do i=1,size(face2)
!     !   do j=1,size(face4)
!     !     if ((abs(p(face2(i),3)-p(face4(j),3))<1.0d-5).and.(abs(p(face4(j),1)-p(face2(i),1)-(x_max-x_min)/2.0d0)<1.0d-5)&
!     !     .and.(abs((p(face2(i),2)-p(face4(j),2))-(y_max-y_min)/2.0d0)<1.0d-5)) then
!     !       face2_temp(i)=face2(i)
!     !       face4_temp(i)=face4(j)
!     !     end if
!     !   enddo
!     ! enddo


!     ! do i=1,size(face1)
!     !   face1(i)=face1_temp(i)
!     !   face3(i)=face3_temp(i)
!     ! enddo

!     ! do i=1,size(face2)
!     !   face2(i)=face2_temp(i)
!     !   face4(i)=face4_temp(i)
!     ! enddo

!     ! ! do i=1,size(face1)
!     ! !   print '(4F7.3)',p(face1(i),3),p(face2(i),3),p(face3(i),3),p(face4(i),3)
!     ! ! enddo

!     ! Nnn_prime = Nnn-size(edge2)-size(edge3)-size(edge4)-size(face3)-size(face4)

!     ! print *,Nnn,Nnn_prime


!     !!!! permute points

!     allocate(perm(Nnn))
!     perm=0
!     perm(1)=vertex1(1)
!     do i=1,size(edge1)
!       perm(1+i)=edge1(i)
!     enddo
!     do i=1,size(edge5)
!       perm(1+size(edge1)+i)=edge5(i)
!     enddo
!     do i=1,size(edge9)
!       perm(1+size(edge1)+size(edge5)+i)=edge9(i)
!     enddo

!     do i=1,size(face1)
!       perm(1+size(edge1)+size(edge5)+size(edge9)+i)=face1(i)
!     enddo
!     do i=1,size(face3)
!       perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+i)=face3(i)
!     enddo
!     do i=1,size(face5)
!       perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+i)=face5(i)
!     enddo


!     ! print *,'toto'

    


!     perm(Nnn_prime+1)=vertex2(1)
!     perm(Nnn_prime+2)=vertex3(1)
!     perm(Nnn_prime+3)=vertex4(1)
!     perm(Nnn_prime+4)=vertex5(1)
!     perm(Nnn_prime+5)=vertex6(1)
!     perm(Nnn_prime+6)=vertex7(1)
!     perm(Nnn_prime+7)=vertex8(1)
!     do i=1,size(edge2)
!       perm(Nnn_prime+7+(i-1)*3+1)=edge2(i)
!       perm(Nnn_prime+7+(i-1)*3+2)=edge3(i)
!       perm(Nnn_prime+7+(i-1)*3+3)=edge4(i)
!     enddo
!     do i=1,size(edge6)
!       perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+1)=edge6(i)
!       perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+2)=edge7(i)
!       perm(Nnn_prime+7+size(edge2)*3+(i-1)*3+3)=edge8(i)
!     enddo
!     do i=1,size(edge10)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+1)=edge10(i)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+2)=edge11(i)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+(i-1)*3+3)=edge12(i)
!     enddo

!     do i=1,size(face2)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+i)=face2(i)
!     enddo
!     do i=1,size(face4)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+i)=face4(i)
!     enddo
!     do i=1,size(face6)
!       perm(Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+size(face4)+i)=face6(i)
!     enddo


!     ! print *,'toto'


    


!     allocate(temp_perm(Nnn))
!     temp_perm=0
!     do i=1,1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+size(face5)
!       temp_perm(perm(i))=1
!     enddo


!     ! print *,'toto'
    

!     do i=1,7+size(edge2)*3+size(edge6)*3+size(edge10)*3+size(face2)+size(face4)+size(face6)
!       ! print *,i,perm(Nnn_prime+i)
!       temp_perm(perm(Nnn_prime+i))=1
!     enddo

!     ! stop

!     ! print *,'toto'


!     j=0
!     do i=1,Nnn
!       if (temp_perm(i)==0) then
!         j=j+1
!         perm(1+size(edge1)+size(edge5)+size(edge9)+size(face1)+size(face3)+size(face5)+j)=i
!       end if
!     enddo
!     ! do i=Nnn+1,Nn
!     !   perm(i)=i
!     ! enddo

!     Nnn_vertex=1
!     Nnn_edge=size(edge1)+size(edge5)+size(edge9)
!     Nnn_face=size(face1)+size(face3)+size(face5)

!     ! print *,'toto'

!     ! stop


!     ! ! allocate(i,j,k,l)
!     ! ! allocate(face5(0),face6(0))

!     ! ! do i=1,Nnn
!     ! !   if (abs(p(i,1)-x_min)<1.0d-4) then
!     ! !     face5=[face5,(/i/)]
!     ! !   else if (abs(p(i,1)-x_max)<1.0d-4) then
!     ! !     face6=[face6,(/i/)]
!     ! !   end if
!     ! ! enddo

!     ! ! allocate(f5_temp(size(face5)),f6_temp(size(face5)))

!     ! ! do i=1,size(face5)
!     ! !   do j=1,size(face6)
!     ! !     if ((abs(p(face5(i),2)-p(face6(j),2))<1.0d-5).and.(abs(p(face5(i),3)-p(face6(j),3))<1.0d-5)) then
!     ! !       f5_temp(i)=face5(i)
!     ! !       f6_temp(i)=face6(j)
!     ! !     end if
!     ! !   enddo
!     ! ! enddo

!     ! ! do i=1,size(face5)
!     ! !   face5(i)=f5_temp(i)
!     ! !   face6(i)=f6_temp(i)
!     ! ! enddo

!     ! ! Nnn_prime = Nnn-size(face5)



!     ! !!!! permute points

!     ! allocate(perm(Nn))
!     ! perm=0
!     ! do i=1,size(face5)
!     !   perm(i)=face5(i)
!     ! enddo

!     ! do i=1,size(face6)
!     !   perm(Nnn-size(face6)+i)=face6(i)
!     ! enddo

!     ! allocate(temp_perm(Nn))
!     ! temp_perm=0
!     ! do i=1,size(face5)
!     !   if ((perm(i)>Nn).or.(perm(i)<1)) print *,i,perm(i)
!     !   temp_perm(perm(i))=1
!     ! enddo

!     ! do i=1,size(face6)
!     !   temp_perm(perm(Nnn-size(face6)+i))=1
!     ! enddo

!     ! j=0
!     ! do i=1,Nnn
!     !   if (temp_perm(i)==0) then
!     !     j=j+1
!     !     perm(size(face5)+j)=i
!     !   end if
!     ! enddo
!     ! do i=Nnn+1,Nn
!     !   perm(i)=i
!     ! enddo





!     p(:,:)=p(perm(:),:)   !!!! Amazing Fortran!!
!     ! p_prime(:,:)=p_prime(perm(:),:)   !!!! Amazing Fortran!!
!     color(:)=color(perm(:))

!     ! print *,'toto'


!     allocate(invperm(Nnn))
!     invperm=0
!     do i=1,Nnn
!       invperm(perm(i))=i
!     enddo

!     ! print *,'toto'
    

!     do i=1,Ne
!       do j=1,Nlocal
!         e(i,j)=invperm(e(i,j))
!       enddo
!     enddo

!     ! print *,'toto'

!     ! deallocate(BC)
!     allocate(BC(0))
!     Nbc=0
!     do i=1,Nnn
!       if (color(i)==111) then
!         BC=[BC,(/i/)]
!         Nbc=Nbc+1
!       end if
!     enddo

!     ! print *,'toto'

    

!     Nee=Ne

    
!     ! !!!! permute elements

!     ! deallocate(perm,temp_perm)
!     ! allocate(perm(Ne))
!     ! j=0
!     ! do i=1,Ne
!     !   ! if (color_element(i)==1) then
!     !     j=j+1
!     !     perm(j)=i
!     !   ! end if
!     ! enddo

!     ! ! print *,j

!     ! Nee=j

    

!     ! allocate(temp_perm(Ne))
!     ! temp_perm=0
!     ! do i=1,Nee
!     !   temp_perm(perm(i))=1
!     ! enddo

!     ! ! stop

!     ! j=0
!     ! do i=1,Ne
!     !   if (temp_perm(i)==0) then
!     !     j=j+1
!     !     perm(Nee+j)=i
!     !   end if
!     ! enddo

!     ! e(:,:)=e(perm(:),:)

    


!     !!!! replace each boundary point with paired one N <- N'

!     allocate(e_prime(Ne,Nlocal))
!     e_prime=e

!     ! ii=0
!     do i=1,Ne
!       do j=1,Nlocal
!         if ((e(i,j)>Nnn_prime).and.(e(i,j)<Nnn_prime+7+1)) then
!           e_prime(i,j)=1
!         else if ((e(i,j)>Nnn_prime+7).and.(e(i,j)<Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3+1)) then
!           ! e_prime(i,j)=e(i,j)-Nnn_prime
!           ! e_prime(i,j)=(e(i,j)-Nnn_prime-7)/3+1
!           e_prime(i,j)=1+(e(i,j)-Nnn_prime-7-1)/3+1
!           ! ii=ii+1
!         else if ((e(i,j)>Nnn_prime+7+size(edge2)*3+size(edge6)*3+size(edge10)*3).and.(e(i,j)<Nnn+1)) then
!           ! e_prime(i,j)=e(i,j)-Nnn_prime-7-size(edge2)*3-size(edge6)*3-size(edge10)*3
!           e_prime(i,j)=e(i,j)-Nnn_prime-6-size(edge2)*2-size(edge6)*2-size(edge10)*2
!         end if
!       enddo
!     enddo

!     ! print *,ii

!     ! stop

!     ! print *,'toto'

!     ! !!!! replace each boundary point with paired one N' <- N

!     ! allocate(e_prime2(Ne,Nlocal))
!     ! e_prime2=e
!     ! do i=1,Ne
!     !   do j=1,Nlocal
!     !     if (e(i,j)<=Nnn-Nnn_prime) then
!     !       e_prime2(i,j)=e(i,j)+Nnn_prime
!     !     end if
!     !   enddo
!     ! enddo



!     !!!!!! mark BC nodes of the unitcell for solving Poisson equation later
!     allocate(color2(Nnn))
!     color2=0
!     color2=color

!     ! print *,'toto'

!     ! do i=1,size(edge1)+size(face1)+size(face2)
!     !     ! if ((abs(p(i,1)-x_min)<1.0d-5).or.(abs(p(i,1)-x_max)<1.0d-5).or.(abs(p(i,2)-y_min)<1.0d-5).or.&
!     !     !     (abs(p(i,2)-y_max)<1.0d-5).or.(abs(p(i,3)-z_min)<1.0d-5).or.(abs(p(i,3)-z_max)<1.0d-5)) then
!     !         color2(i)=111
!     !     ! else if (color00(i)==1) then
!     !     !     color0(i)=1
!     !     ! end if
!     ! enddo
!     ! do i=Nnn_prime+1,Nnn
!     !   color2(i)=111
!     ! enddo


!     allocate(BC2(0))
!     Nbc2=0
!     do i=1,Nnn
!       if (color2(i)==111) then
!         BC2=[BC2,(/i/)]
!         Nbc2=Nbc2+1
!       end if
!     enddo

!     ! print *,'toto'



!     deallocate(x_min,x_max,y_min,y_max,z_min,z_max)
!     deallocate(i,j,k,l)
!     ! deallocate(face5,face6,f5_temp,f6_temp)
!     deallocate(perm,temp_perm,invperm)


!   end subroutine set_periodic_boundary_mesh_3D_FCC






!   subroutine set_higher_degree_polynomials_3(Nn,Ne,Nlocal,point,ele,color,Nbc,BC,name,dgr_fem)
!     integer,intent(out) :: Nn,Ne
!     integer,intent(inout) :: Nlocal
!     double precision,dimension(:,:),allocatable,intent(out) :: point
!     integer,dimension(:,:),allocatable,intent(out) :: ele
!     integer,dimension(:),allocatable,intent(out) :: color
!     integer,intent(inout) :: Nbc
!     integer,dimension(:),allocatable,intent(out) :: BC
!     character(len=*), intent(in) :: name,dgr_fem

!     integer,allocatable :: i,k,l,ii,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3
!     double precision,allocatable :: x_min,x_max,y_min,y_max,z_min,z_max
!     integer,dimension(:,:),allocatable :: edge0,face0
!     double precision,dimension(:,:),allocatable :: point0,pointe0
!     integer,dimension(:),allocatable :: color0,colore0
!     double precision, dimension(:,:), allocatable :: pointex,pointey,pointez,pointfx,pointfy,pointfz

!     allocate(i,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!     allocate(x_min,x_max,y_min,y_max,z_min,z_max)

!     open(10,file=trim(name)//'.1.edge',status='old')
!     read (10,*) Ng0
!     allocate(edge0(1:Ng0,1:2))
!     do i=1,Ng0
!         read(10,*) dummy0,edge1,edge2
!         edge0(i,1)=edge1+1
!         edge0(i,2)=edge2+1
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.node',status='old')
!     read(10,*) Nn0
!     allocate(point0(1:Nn0,1:3))
!     ! allocate(color(1:Nn0))
!     do i=1,Nn0
!         read(10,*) dummy0, point0(i,1), point0(i,2), point0(i,3)!, color(i)
!     enddo
!     close(10)


!     open(10,file=trim(name)//'.1.ele',status='old')
!     read(10,*) Ne
!     allocate(ele(1:Ne,1:Nlocal))
!     do i=1,Ne
!     read(10,*) dummy0,g01,g02,g03,g04
!     ele(i,1)=g01+1
!     ele(i,2)=g02+1
!     ele(i,3)=g03+1
!     ele(i,4)=g04+1
!     end do
!     close(10)


!     open(10,file=trim(name)//'.1.face',status='old')
!     read (10,*) Nf0
!     allocate(face0(1:Nf0,1:3))
!     do i=1,Nf0
!         read(10,*) dummy0,face1,face2,face3
!         face0(i,1)=face1+1
!         face0(i,2)=face2+1
!         face0(i,3)=face3+1
!     enddo
!     close(10)



!     x_min = minval(point0(:,1))
!     x_max = maxval(point0(:,1))
!     y_min = minval(point0(:,2))
!     y_max = maxval(point0(:,2))
!     z_min = minval(point0(:,3))
!     z_max = maxval(point0(:,3))

!     allocate(color0(1:Nn0))
!     color0=0


!     allocate(BC(0))
!     Nbc=0
!     do i=1,Nn0
!         if ((abs(point0(i,1)-x_min)<1.0d-6).or.(abs(point0(i,1)-x_max)<1.0d-6).or.(abs(point0(i,2)-y_min)<1.0d-6).or.&
!             (abs(point0(i,2)-y_max)<1.0d-6).or.(abs(point0(i,3)-z_min)<1.0d-6).or.(abs(point0(i,3)-z_max)<1.0d-6)) then
!             color0(i)=111
!             BC=[BC,(/i/)]
!             Nbc=Nbc+1
!         end if
!     enddo

!     print *,Nbc


!     if (dgr_fem=='p2') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p2 !!!!!!!!!!!!!!!!!!!! !!! Could be accelerated by MPI or CUDA
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
  
!       allocate(pointe0(1:Ng0,1:3))
!       allocate(colore0(1:Ng0))
!       ! allocate(colore_face(1:Ng))
  
  
!       colore0(:)=0
!       ! colore_face0(:)=0
  
!       do i=1,Ng0
!           pointe0(i,1)=(point0(edge0(i,1),1)+point0(edge0(i,2),1))/2.0d0
!           pointe0(i,2)=(point0(edge0(i,1),2)+point0(edge0(i,2),2))/2.0d0
!           pointe0(i,3)=(point0(edge0(i,1),3)+point0(edge0(i,2),3))/2.0d0
  
!           if ((color0(edge0(i,1))==111).and.(color0(edge0(i,2))==111)) then
!               if ((abs(pointe0(i,1)-x_min)<1.0d-6).or.(abs(pointe0(i,1)-x_max)<1.0d-6).or.(abs(pointe0(i,2)-y_min)<1.0d-6).or.&
!                   (abs(pointe0(i,2)-y_max)<1.0d-6).or.(abs(pointe0(i,3)-z_min)<1.0d-6).or.(abs(pointe0(i,3)-z_max)<1.0d-6)) then
!                       colore0(i)=111
!                       BC=[BC,(/i+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!           end if
      
!       enddo
  
  
!       Nn=Nn0+Ng0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)/=111) then
!               color(i)=0
!           else
!               color(i)=111
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)/=111) then
!               color(i+Nn0)=0
!           else
!               color(i+Nn0)=111
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo

!       allocate(pointex(1:Ne,1:6))
!       allocate(pointey(1:Ne,1:6))
!       allocate(pointez(1:Ne,1:6))

!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,2)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,2)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,3)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,3)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,3)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,4)=point0(ele(:,1),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,4)=point0(ele(:,1),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,4)=point0(ele(:,1),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,5)=point0(ele(:,2),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,5)=point0(ele(:,2),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,5)=point0(ele(:,2),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,6)=point0(ele(:,3),1)+1.0d0/2.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+1.0d0/2.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+1.0d0/2.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))

!       ii=0
!       do i=1,Ne
!         do l=1,6
!             do k=1,Ng0
!                 if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-6).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-6)&
!                                         .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-6)) then
!                     ele(i,l+4)=k+Nn0
!                     ii=ii+1
!                 endif
!             enddo
!         enddo
!       enddo

!       if (ii/=Ne*6) then
!         print *,'fail to build p2 elements'
!         stop
!       end if

!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
  
  
!       ! do i=1,Ne
!       !     do k=1,Ng0
!       !         if (comp((/ele(i,1),ele(i,2)/),edge0(k,:))==2) then
!       !             ele(i,5)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,6)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,3)/),edge0(k,:))==2) then
!       !             ele(i,7)=Nn0+k
!       !         else if (comp((/ele(i,1),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,8)=Nn0+k
!       !         else if (comp((/ele(i,2),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,9)=Nn0+k
!       !         else if (comp((/ele(i,3),ele(i,4)/),edge0(k,:))==2) then
!       !             ele(i,10)=Nn0+k
!       !         endif
!       !     enddo
!       ! enddo

!     else if (dgr_fem=='p3') then

!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!! p3 !!!!!!!!!!!!!!!!!!!!
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
!       ! allocate(pointe(1:(Ng*2+Nf),1:3))
!       allocate(pointe0(1:(Ng0*2+Nf0),1:3))
!       allocate(colore0(1:(Ng0*2+Nf0)))
!       ! allocate(colore_face(1:Ng))
  
!       colore0(:)=0
  
!       do i=0,Ng0*2-1,2
!           pointe0(i+1,1)=point0(edge0(i/2+1,1),1)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+1,2)=point0(edge0(i/2+1,1),2)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+1,3)=point0(edge0(i/2+1,1),3)+1.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
!           pointe0(i+2,1)=point0(edge0(i/2+1,1),1)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),1)-point0(edge0(i/2+1,1),1))
!           pointe0(i+2,2)=point0(edge0(i/2+1,1),2)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),2)-point0(edge0(i/2+1,1),2))
!           pointe0(i+2,3)=point0(edge0(i/2+1,1),3)+2.0d0/3.0d0*(point0(edge0(i/2+1,2),3)-point0(edge0(i/2+1,1),3))
  
!           if ((color0(edge0(i/2+1,1))==111).and.(color0(edge0(i/2+1,2))==111)) then
!               if ((abs(pointe0(i+1,1)-x_min)<1.0d-4).or.(abs(pointe0(i+1,1)-x_max)<1.0d-4).or.(abs(pointe0(i+1,2)-y_min)<1.0d-4).or.&
!                   (abs(pointe0(i+1,2)-y_max)<1.0d-4).or.(abs(pointe0(i+1,3)-z_min)<1.0d-4).or.(abs(pointe0(i+1,3)-z_max)<1.0d-4)) then
!                       colore0(i+1)=111
!                       BC=[BC,(/i+1+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!               if ((abs(pointe0(i+2,1)-x_min)<1.0d-4).or.(abs(pointe0(i+2,1)-x_max)<1.0d-4).or.(abs(pointe0(i+2,2)-y_min)<1.0d-4).or.&
!                   (abs(pointe0(i+2,2)-y_max)<1.0d-4).or.(abs(pointe0(i+2,3)-z_min)<1.0d-4).or.(abs(pointe0(i+2,3)-z_max)<1.0d-4)) then
!                       colore0(i+2)=111
!                       BC=[BC,(/i+2+Nn0/)]
!                       Nbc=Nbc+1
!               end if
!           end if
!       enddo

!       print *,Nbc
  
!       do i=1,Nf0
!           pointe0(2*Ng0+i,1)=1.0d0/3.0d0*(point0(face0(i,1),1)+point0(face0(i,2),1)+point0(face0(i,3),1))
!           pointe0(2*Ng0+i,2)=1.0d0/3.0d0*(point0(face0(i,1),2)+point0(face0(i,2),2)+point0(face0(i,3),2))
!           pointe0(2*Ng0+i,3)=1.0d0/3.0d0*(point0(face0(i,1),3)+point0(face0(i,2),3)+point0(face0(i,3),3))
  
!           if ((color0(face0(i,1))==111).and.(color0(face0(i,2))==111).and.(color0(face0(i,3))==111)) then
!               if ((abs(pointe0(i,1)-x_min)<1.0d-2).or.(abs(pointe0(i,1)-x_max)<1.0d-2).or.(abs(pointe0(i,2)-y_min)<1.0d-2).or.&
!                   (abs(pointe0(i,2)-y_max)<1.0d-2).or.(abs(pointe0(i,3)-z_min)<1.0d-2).or.(abs(pointe0(i,3)-z_max)<1.0d-2)) then
  
!                   colore0(i+Ng0*2)=111
!                   BC=[BC,(/i+Nn0+Ng0*2/)]
!                   Nbc=Nbc+1
  
!               end if
!           end if
  
!       enddo

!       print *,Nbc
  
!       Nn=Nn0+Ng0*2+Nf0
!       allocate(point(1:Nn,1:3))
!       allocate(color(1:Nn))
!       ! allocate(color0_face(1:Nn))
!       do i=1,Nn0
!           point(i,1)=point0(i,1)
!           point(i,2)=point0(i,2)
!           point(i,3)=point0(i,3)
!           if (color0(i)/=111) then
!               color(i)=0
!           else
!               color(i)=111
!           end if
!           ! color(i)=color0(i)
!           !color0_face(i)=color_face(i)
!       enddo
!       do i=1,Ng0*2+Nf0
!           point(i+Nn0,1)=pointe0(i,1)
!           point(i+Nn0,2)=pointe0(i,2)
!           point(i+Nn0,3)=pointe0(i,3)
!           if (colore0(i)/=111) then
!               color(i+Nn0)=0
!           else
!               color(i+Nn0)=111
!           end if
!           ! color(i+Nn0)=colore0(i)
!           !color0_face(i+Nn)=colore_face(i)
!       enddo
  
  
!       allocate(pointex(1:Ne,1:12))
!       allocate(pointey(1:Ne,1:12))
!       allocate(pointez(1:Ne,1:12))
  
!       pointex(:,1)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,1)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,1)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,2)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,2),1)-point0(ele(:,1),1))
!       pointey(:,2)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,2),2)-point0(ele(:,1),2))
!       pointez(:,2)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,2),3)-point0(ele(:,1),3))
!       pointex(:,3)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,3)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,3)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,4)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,3),1)-point0(ele(:,2),1))
!       pointey(:,4)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,3),2)-point0(ele(:,2),2))
!       pointez(:,4)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,3),3)-point0(ele(:,2),3))
!       pointex(:,5)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,5)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,5)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,6)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,1),1)-point0(ele(:,3),1))
!       pointey(:,6)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,1),2)-point0(ele(:,3),2))
!       pointez(:,6)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,1),3)-point0(ele(:,3),3))
!       pointex(:,7)=point0(ele(:,1),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,7)=point0(ele(:,1),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,7)=point0(ele(:,1),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,8)=point0(ele(:,1),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,1),1))
!       pointey(:,8)=point0(ele(:,1),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,1),2))
!       pointez(:,8)=point0(ele(:,1),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,1),3))
!       pointex(:,9)=point0(ele(:,2),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,9)=point0(ele(:,2),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,9)=point0(ele(:,2),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
  
!       pointex(:,10)=point0(ele(:,2),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,2),1))
!       pointey(:,10)=point0(ele(:,2),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,2),2))
!       pointez(:,10)=point0(ele(:,2),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,2),3))
!       pointex(:,11)=point0(ele(:,3),1)+1.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,11)=point0(ele(:,3),2)+1.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,11)=point0(ele(:,3),3)+1.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
!       pointex(:,12)=point0(ele(:,3),1)+2.0d0/3.0d0*(point0(ele(:,4),1)-point0(ele(:,3),1))
!       pointey(:,12)=point0(ele(:,3),2)+2.0d0/3.0d0*(point0(ele(:,4),2)-point0(ele(:,3),2))
!       pointez(:,12)=point0(ele(:,3),3)+2.0d0/3.0d0*(point0(ele(:,4),3)-point0(ele(:,3),3))
  
  
!       ii=0
!       do i=1,Ne
!           do l=1,12
!               do k=1,2*Ng0
!                   if ((abs(pointex(i,l)-point(k+Nn0,1))<1.0d-4).and.(abs(pointey(i,l)-point(k+Nn0,2))<1.0d-4)&
!                                           .and.(abs(pointez(i,l)-point(k+Nn0,3))<1.0d-4)) then
!                       ele(i,l+4)=k+Nn0
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*12) then
!         print *,'fail to build p2 elements at edge points'
!         stop
!       end if
  
  
  
  
  
!       allocate(pointfx(1:Ne,1:4))
!       allocate(pointfy(1:Ne,1:4))
!       allocate(pointfz(1:Ne,1:4))
  
  
!       pointfx(:,1)=1.0d0/3.0d0*(point0(ele(:,2),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,1)=1.0d0/3.0d0*(point0(ele(:,2),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,1)=1.0d0/3.0d0*(point0(ele(:,2),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,2)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,3),1)+point0(ele(:,4),1))
!       pointfy(:,2)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,3),2)+point0(ele(:,4),2))
!       pointfz(:,2)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,3),3)+point0(ele(:,4),3))
!       pointfx(:,3)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,4),1))
!       pointfy(:,3)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,4),2))
!       pointfz(:,3)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,4),3))
!       pointfx(:,4)=1.0d0/3.0d0*(point0(ele(:,1),1)+point0(ele(:,2),1)+point0(ele(:,3),1))
!       pointfy(:,4)=1.0d0/3.0d0*(point0(ele(:,1),2)+point0(ele(:,2),2)+point0(ele(:,3),2))
!       pointfz(:,4)=1.0d0/3.0d0*(point0(ele(:,1),3)+point0(ele(:,2),3)+point0(ele(:,3),3))
  
  
!       ! allocate(node(1:Ne,1:4))
  
!       ii=0
!       do i=1,Ne
!           do l=1,4
!               do k=1,Nf0
!                   if ((abs(pointfx(i,l)-point(k+Nn0+Ng0*2,1))<1.0d-5).and.(abs(pointfy(i,l)-point(k+Nn0+Ng0*2,2))<1.0d-5)&
!                                           .and.(abs(pointfz(i,l)-point(k+Nn0+Ng0*2,3))<1.0d-5)) then
!                       ele(i,l+16)=k+Nn0+Ng0*2
!                       ii=ii+1
!                   endif
!               enddo
!           enddo
!       enddo

!       if (ii/=Ne*4) then
!         print *,'fail to build p2 elements at face points'
!         stop
!       end if



!       deallocate(color,BC)
!       allocate(color(Nn))
!       color=0

!       do i=1,Nn
!           if ((abs(point(i,1)-x_min)<1.0d-5).or.(abs(point(i,1)-x_max)<1.0d-5).or.(abs(point(i,2)-y_min)<1.0d-5).or.&
!               (abs(point(i,2)-y_max)<1.0d-5).or.(abs(point(i,3)-z_min)<1.0d-5).or.(abs(point(i,3)-z_max)<1.0d-5)) then
!               color(i)=111
!           ! else if (color00(i)==1) then
!           !     color0(i)=1
!           end if
!       enddo


!       allocate(BC(0))
!       Nbc=0
!       do i=1,Nn
!         if (color(i)==111) then
!           BC=[BC,(/i/)]
!           Nbc=Nbc+1
!         end if
!       enddo
  
!       deallocate(pointex)
!       deallocate(pointey)
!       deallocate(pointez)
!       deallocate(pointfx)
!       deallocate(pointfy)
!       deallocate(pointfz)
  
      
!       end if !!! end p2/p3 selection


!       deallocate(edge0)
!       deallocate(point0)
!       deallocate(color0)
!       deallocate(face0)
!       deallocate(pointe0)
!       deallocate(colore0)
      

!       deallocate(i,k,l,Ng0,Nn0,Nf0,dummy0,edge1,edge2,g01,g02,g03,g04,face1,face2,face3)
!       deallocate(x_min,x_max,y_min,y_max,z_min,z_max)


!   end subroutine set_higher_degree_polynomials_3





!   subroutine set_localization_region(Nn,Ne,Nlocal,point,ele,Nbat,at,Ne_set)
!     integer,intent(in) :: Nn,Ne,Nlocal,Nbat
!     double precision,dimension(:,:),intent(in) :: point
!     integer,dimension(:,:),intent(inout) :: ele
!     type(atom),dimension(:),intent(in) :: at
!     integer,dimension(:,:),allocatable,intent(inout) :: Ne_set

!     integer :: i,j,k,ii
!     double precision,dimension(:,:),allocatable :: ele_centroid
!     integer,dimension(:),allocatable :: r_centroid
!     double precision :: r0,r
!     integer,dimension(:,:),allocatable :: ele_temp


!     call compute_centroid_of_elements(Ne,ele_centroid)
!     allocate(r_centroid(Ne))
!     do i=1,Ne
!         r0=1.0d10 !!! arbitrary large number
!         k=0
!         do j=1,Nbat
!             r=sqrt((ele_centroid(i,1)-at(j)%c(1))**2+(ele_centroid(i,2)-at(j)%c(2))**2+(ele_centroid(i,3)-at(j)%c(3))**2)
!             if (r<=r0) then
!                 r0=r
!                 k=j
!             end if
!         enddo
!         if (k==0) then
!           print *,'no atom found to be the closest one.'
!           stop
!         end if
!         r_centroid(i)=k
!     enddo

!     allocate(ele_temp(Ne,Nlocal))
!     allocate(Ne_set(Nbat,2))
!     k=0
!     do j=1,Nbat
!         Ne_set(j,1)=k+1
!         do i=1,Ne
!             if (r_centroid(i)==j) then
!                 k=k+1
!                 ele_temp(k,:)=ele(i,:)
!             end if
!         enddo
!         Ne_set(j,2)=k
!     enddo

!     ele=ele_temp


!   end subroutine set_localization_region



!   subroutine set_localization_region2(Nn,Ne,Nnn,Nee,point,ele,Ne_set)
!     integer,intent(in) :: Nn,Ne,Nnn,Nee
!     double precision,dimension(:,:),intent(in) :: point
!     integer,dimension(:,:),intent(inout) :: ele
!     ! type(atom),dimension(:),intent(in) :: at
!     integer,dimension(:,:),allocatable,intent(inout) :: Ne_set

!     ! integer :: i,j,k,ii
!     ! double precision,dimension(:,:),allocatable :: ele_centroid
!     ! integer,dimension(:),allocatable :: r_centroid
!     ! double precision :: r0,r
!     ! integer,dimension(:,:),allocatable :: ele_temp


!     ! call compute_centroid_of_elements(Ne,ele_centroid)
!     ! allocate(r_centroid(Ne))
!     ! do i=1,Ne
!     !     r0=1.0d10 !!! arbitrary large number
!     !     k=0
!     !     do j=1,Nbat
!     !         r=sqrt((ele_centroid(i,1)-at(j)%c(1))**2+(ele_centroid(i,2)-at(j)%c(2))**2+(ele_centroid(i,3)-at(j)%c(3))**2)
!     !         if (r<=r0) then
!     !             r0=r
!     !             k=j
!     !         end if
!     !     enddo
!     !     if (k==0) then
!     !       print *,'no atom found to be the closest one.'
!     !       stop
!     !     end if
!     !     r_centroid(i)=k
!     ! enddo

!     ! allocate(ele_temp(Ne,Nlocal))
!     allocate(Ne_set(2,2))
!     Ne_set(1,1)=1
!     Ne_set(1,2)=Nee
!     Ne_set(2,1)=Nee+1
!     Ne_set(2,2)=Ne

!     ! k=0
!     ! do j=1,Nbat
!     !     Ne_set(j,1)=k+1
!     !     do i=1,Ne
!     !         if (r_centroid(i)==j) then
!     !             k=k+1
!     !             ele_temp(k,:)=ele(i,:)
!     !         end if
!     !     enddo
!     !     Ne_set(j,2)=k
!     ! enddo

!     ! ele=ele_temp


!   end subroutine set_localization_region2




!   subroutine initial_guess(meanfield,Nbat,Nn,Nstates,psi_0,psi_i,name)
!     character(len=*), intent(in) :: meanfield
!     integer,intent(in) :: Nbat,Nn,Nstates
!     double precision,dimension(:),allocatable,intent(out) :: psi_0
!     double precision,dimension(:,:),allocatable,intent(out) :: psi_i
!     character(len=*), intent(in) :: name

!     double precision,dimension(:,:),allocatable :: r_init,n_init
!     integer,dimension(:),allocatable :: Nn_init
!     integer,allocatable :: io,lb,ub
!     integer,allocatable :: i,k,ll
!     double precision,allocatable :: dummy_real,rxyz
!     character(len=:), allocatable :: charI,file_id
    

!     if (meanfield=='dft') then

!         allocate(psi_0(1:Nn))
!         psi_0=0.0d0
!         allocate(r_init(25000,Nbat),n_init(25000,Nbat))
!         allocate(Nn_init(Nbat))
!         allocate(io,lb,ub,i,k,ll)
!         allocate(dummy_real,rxyz)
!         allocate(character(len=10) :: charI)

!         do i=1,Nbat

!             Nn_init(i)=0

!             k=at(i)%core
!             write(charI,"(I5)"), k
!             open(12,file='../../database_muffins/at_'//trim(adjustl(charI))//'.lda_p2_rnv',status='old')
            
!             ! do
!             !     read(12,*,end=10) r_init(Nn_init+1),dummy_real,n_init(Nn_init+1)
!             !     Nn_init=Nn_init+1
!             ! enddo
!             do 
!                 READ(12,*,iostat=io) r_init(Nn_init(i)+1,i),dummy_real,n_init(Nn_init(i)+1,i)
!                 IF (io/=0) EXIT
!                 Nn_init(i)=Nn_init(i)+1
!             enddo

!             close(12)

!         enddo

!         r_init=r_init/1.0d-10!/bohr
!         n_init=n_init*1.0d-30!/bohr**3

!         do i=1,Nn
!           do ll=1,Nbat

!               rxyz=distance(point(i,:),at(ll)%c(:))

!               call find_interval(r_init(:,ll), Nn_init(ll), rxyz*bohr, lb, ub)

!               psi_0(i)=psi_0(i)+((n_init(ub,ll)-n_init(lb,ll))/(r_init(ub,ll)-r_init(lb,ll))*(rxyz*bohr-r_init(lb,ll))&
!               +n_init(lb,ll))*bohr**3

!           enddo
!         enddo

!         deallocate(r_init,n_init)
!         deallocate(Nn_init)
!         deallocate(io,lb,ub,i,k,ll)
!         deallocate(dummy_real,rxyz)
!         deallocate(charI)

!     else if (meanfield=='hf') then

!         allocate(psi_i(1:Nn,1:Nstates+1))
!         allocate(i,k)
!         allocate(character(len=10) :: file_id)
!         do k=1,Nstates+1
!         write (file_id, '(I0)') k
!         open (unit=20,file=trim(name)//'_p2_dft_1.psi'//trim(file_id),status='old')
!         do i=1,Nn
!             read(20,*) psi_i(i,k)
!         enddo
!         close (20)
!         enddo

!         deallocate(k)
!         deallocate(file_id)

!     end if



!   end subroutine initial_guess



!   subroutine construct_CSR_matrix(neigh_AB,volumegweight,A,B,B0,A00,IA,JA,IA_pntrb,IA_pntre,neigh_NnToNg&
!                                 ,nnza,Nn,Ne,Nlocal,Nquadrature)
!     type(LinkedList),dimension(:),allocatable,intent(out) :: neigh_AB,neigh_NnToNg
!     double precision,dimension(:),allocatable,intent(out) :: volumegweight,A,B,B0,A00
!     integer,dimension(:),allocatable,intent(out) :: IA,JA,IA_pntrb,IA_pntre
!     integer,intent(out) :: nnza
!     integer,intent(in) :: Nn,Ne,Nlocal,Nquadrature

!     integer,allocatable :: i,ii,l
!     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: temp

!     allocate(i,ii,l)


!     allocate(neigh_AB(Nn))

!     call set_linkedlistAB(Nn,Ne,Nlocal,Nquadrature,nnza)

!     allocate(volumegweight(1:Ne*Nquadrature))
!     call construct_volumegweight(Ne,Nquadrature)

!     ! ii = 0
!     ! do i=1,Nn
!     !   ii=ii+neigh_AB(i)%size
!     ! enddo

!     ! nnza = ii

!     ! allocate(A(nnza))
!     ! allocate(B(nnza))
!     allocate(B0(nnza))
!     allocate(A00(nnza))
!     ! allocate(IA(Nn+1))
!     ! allocate(JA(nnza))
!     ! ! allocate(IA0(Nn+1))
!     ! ! allocate(JA0(nnza))
!     ! ! allocate(V(nnza))
!     ! ! allocate(V_i(nnza))


!     ! allocate(temp(1:2))
!     ! ii=0
!     ! do i=1,Nn
!     ! IA(i)=ii+1
!     ! do l=1,neigh_AB(i)%size
!     ! ii=ii+1
!     ! JA(ii)=neigh_AB(i)%get(l)
!     ! temp=neigh_AB(i)%getab(l)
!     ! A(ii)=dble(temp(1))
!     ! B(ii)=dble(temp(2))
!     ! enddo
!     ! enddo
!     ! IA(Nn+1)=nnza+1

!     ! allocate(IA_pntrb(Nn+1))
!     ! allocate(IA_pntre(Nn+1))
!     ! IA_pntrb=IA(1:Nn)
!     ! IA_pntre=IA(2:Nn+1)
!     ! deallocate(temp)

!     allocate(neigh_NnToNg(1:Ne*Nquadrature))
!     call construct_NnToNg(Ne,Nquadrature,Nlocal)

    
!     deallocate(i,ii,l)


!   end subroutine construct_CSR_matrix


!   subroutine construct_CSR_matrix_pbc(neigh_AB,volumegweight,A,B,B0,A00,IA,JA,IA_pntrb,IA_pntre,neigh_NnToNg&
!     ,nnza,Nn,Nnn,Nnn_prime,Ne,Nee,Nlocal,Nquadrature)
!     type(LinkedList),dimension(:),allocatable,intent(out) :: neigh_AB,neigh_NnToNg
!     double precision,dimension(:),allocatable,intent(out) :: volumegweight,A,B,B0,A00
!     integer,dimension(:),allocatable,intent(out) :: IA,JA,IA_pntrb,IA_pntre
!     integer,intent(out) :: nnza
!     integer,intent(in) :: Nn,Nnn,Nnn_prime,Ne,Nee,Nlocal,Nquadrature

!     integer,allocatable :: i,ii,l
!     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: temp

!     allocate(i,ii,l)


!     allocate(neigh_AB(Nn))

!     call set_linkedlistAB_pbc(Nn,Nnn,Nnn_prime,Ne,Nee,Nlocal,Nquadrature,nnza)

!     allocate(volumegweight(1:Ne*Nquadrature))
!     call construct_volumegweight(Ne,Nquadrature)

!     allocate(B0(nnza))
!     allocate(A00(nnza))

!     allocate(neigh_NnToNg(1:Ne*Nquadrature))
!     call construct_NnToNg(Ne,Nquadrature,Nlocal)


!     deallocate(i,ii,l)


!     end subroutine construct_CSR_matrix_pbc


!   ! subroutine perform_DFT()



!   !   print *, '***'
!   !   print *," ------------------------------------------"
!   !   print *,"|           SCF-iteration starts           |"
!   !   print *," ------------------------------------------"
!   !   print *, '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'


!   !   do while (.true.)
    
!   !       print *, 'SCF-Cycle ----',it

!   !       if (it>0) ni_old=ni
      
!   !       ni=nq

!   !       if (it>0) call compute_gauss_nodes(Nn,Ne,Nquadrature,Nstates,psi(1:Nn,1:Nstates),psi_point_g)

!   !       if (it>0) call set_BC(Nn,Nbc,Ne,Nquadrature,Nstates,2.0d0,ks_poisson_bc0,0,0)

!   !       call hartreepotential(Nn,Ne,Nquadrature,Nstates,Nbc,2.0d0,it,0)

!   ! end subroutine perform_DFT


!     subroutine compute_density(Nn,Ne,Nquadrature,Nstates,Nempty,nb_shared_orbitals,psi,psi_point_g,nq,nq_g)
!         integer,intent(in) :: Nn,Ne,Nquadrature,Nstates,Nempty,nb_shared_orbitals
!         double precision,dimension(:,:),intent(in) :: psi,psi_point_g
!         double precision,dimension(:),intent(inout) :: nq,nq_g

!         integer :: i

!         nq=0.0d0
!         nq_g=0.0d0

!         do i=1,Nstates!-9
!           nq(:)=nq(:)+2.0d0*psi(:,i)**2
!           nq_g(:)=nq_g(:)+2.0d0*psi_point_g(:,i)**2
!         enddo

!         ! ! do i=1,Nstates-nb_shared_orbitals*Nempty
!         ! do i=1,Nstates-Nempty/2
!         ! ! do i=1,Nstates-1
!         !     nq(:)=nq(:)+2.0d0*psi(:,i)**2
!         !     nq_g(:)=nq_g(:)+2.0d0*psi_point_g(:,i)**2
!         ! enddo

!         ! ! do i=Nstates-nb_shared_orbitals*Nempty+1,Nstates
!         ! do i=Nstates-Nempty/2+1,Nstates
!         ! ! do i=Nstates-1+1,Nstates
!         !     ! nq(:)=nq(:)+2.0d0*psi(:,i)**2*nb_shared_orbitals/3.0d0
!         !     ! nq_g(:)=nq_g(:)+2.0d0*psi_point_g(:,i)**2*nb_shared_orbitals/3.0d0
!         !     nq(:)=nq(:)+psi(:,i)**2
!         !     nq_g(:)=nq_g(:)+psi_point_g(:,i)**2
!         ! enddo

!         ! do i=Nstates+1,Nempty/2
!         !     ! nq(:)=nq(:)+2.0d0*psi(:,i)**2*nb_shared_orbitals/3.0d0
!         !     ! nq_g(:)=nq_g(:)+2.0d0*psi_point_g(:,i)**2*nb_shared_orbitals/3.0d0
!         !     nq(:)=nq(:)+psi(:,i)**2
!         !     nq_g(:)=nq_g(:)+psi_point_g(:,i)**2
!         ! enddo

!     end subroutine compute_density




!   subroutine compute_values_on_gauss_nodes(Nn,Ne,Nquadrature,col,node_vectors,gauss_node_vectors)
!     integer,intent(in) :: Nn,Ne,Nquadrature,col
!     double precision,dimension(Nn,col),intent(in) :: node_vectors
!     double precision,dimension(Ne*Nquadrature,col),intent(inout) :: gauss_node_vectors

!     call mkl_dcsrmm('N',Ne*Nquadrature,col,Nn,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA_pntrb,NnToNg_IA_pntre&
!                                                 ,node_vectors,Nn,0.0d0,gauss_node_vectors,Ne*Nquadrature)

!   end subroutine compute_values_on_gauss_nodes

!   subroutine compute_values_on_gauss_nodes_vector(Nn,Ne,Nquadrature,node_vectors,gauss_node_vectors)
!     integer,intent(in) :: Nn,Ne,Nquadrature
!     double precision,dimension(Nn),intent(in) :: node_vectors
!     double precision,dimension(Ne*Nquadrature),intent(inout) :: gauss_node_vectors

!     call mkl_dcsrmv('N',Ne*Nquadrature,Nn,1.0d0,matdescra,NnToNg,NnToNg_JA,NnToNg_IA_pntrb,NnToNg_IA_pntre&
!                                                 ,node_vectors,0.0d0,gauss_node_vectors)

!   end subroutine compute_values_on_gauss_nodes_vector


!   subroutine compute_values_on_gauss_nodes_pbc(Nn,Ne,Nquadrature,col,node_vectors,gauss_node_vectors)
!     integer,intent(in) :: Nn,Ne,Nquadrature,col
!     double precision,dimension(Nn,col),intent(in) :: node_vectors
!     double precision,dimension(Ne*Nquadrature,col),intent(inout) :: gauss_node_vectors

!     call mkl_dcsrmm('N',Ne*Nquadrature,col,Nn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc_pntrb,NnToNg_IA_pbc_pntre&
!                                                 ,node_vectors,Nn,0.0d0,gauss_node_vectors,Ne*Nquadrature)

!   end subroutine compute_values_on_gauss_nodes_pbc

!   subroutine compute_values_on_gauss_nodes_pbc_vector(Nn,Ne,Nquadrature,node_vectors,gauss_node_vectors)
!     integer,intent(in) :: Nn,Ne,Nquadrature
!     double precision,dimension(Nn),intent(in) :: node_vectors
!     double precision,dimension(Ne*Nquadrature),intent(inout) :: gauss_node_vectors

!     call mkl_dcsrmv('N',Ne*Nquadrature,Nn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc_pntrb,NnToNg_IA_pbc_pntre&
!                                                 ,node_vectors,0.0d0,gauss_node_vectors)

!   end subroutine compute_values_on_gauss_nodes_pbc_vector


!   subroutine convert_psi_gaussnodes_to_ndoes(Nnn,Nee,Nquadrature,Norb,psi_g,psi)
!       integer,intent(in) :: Nnn,Nee,Nquadrature,Norb
!       double precision,dimension(:,:),intent(in) :: psi_g
!       double precision,dimension(:,:),intent(inout) :: psi

!       integer :: i,j
!       double precision,dimension(:,:),allocatable :: psi_g_temp,temp
!       !!! for pardiso !!!
!       integer :: MAXFCT,MNUM,MTYPE,MSGLVL,PHASE,idum,info
!       integer(8),dimension(:),allocatable :: pt
!       integer,dimension(:),allocatable :: iparm

!       allocate(psi_g_temp(Nee*Nquadrature,Norb))
!       allocate(temp(Nnn,Norb))

!       ! do i=1,Norb
!       !     do j=1,Nee*Nquadrature
!       !         psi_g_temp(j,i)=psi_g(j,i)*volumegweight_pbc(j)
!       !     enddo
!       ! enddo

!       !$omp parallel do default(shared) private(i,j) schedule(static)
!       do i=1,Norb
!           do j=1,Nee*Nquadrature
!               psi_g_temp(j,i)=psi_g(j,i)*volumegweight_pbc(j)
!           end do
!       end do
!       !$omp end parallel do

!       call mkl_dcsrmm('T',Nee*Nquadrature,Norb,Nnn,1.0d0,matdescra,NnToNg_pbc,NnToNg_JA_pbc,NnToNg_IA_pbc(1),NnToNg_IA_pbc(2)&
!       ,psi_g_temp,Nee*Nquadrature,0.0d0,temp(1,1),Nnn)


!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       !!!!   solve using Pardiso   !!!!
!       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!       MAXFCT=1
!       MNUM=1
!       MTYPE=1     ! 1 for real and spd 3 for complex and sdp
!       MSGLVL=0     !0- no output, 1- output
!       allocate(pt(64))
!       allocate(iparm(64))
!       pt=0
!       call pardisoinit(PT,MTYPE,IPARM)
!       !IPARM(11,:)=0 ! disable scaling
!       ! IPARM(25)=1 ! parallel omp rhs solve
!       ! IPARM(11)=0 ! disable scaling (taking care by feast fpm(41))
!       ! IPARM(6)=1 ! solution and rhs are input/output, attention zaux is always used

!       PHASE=13 ! 12 ! 13
!       call pardiso(PT,MAXFCT,MNUM,MTYPE,PHASE,Nnn,S_prime0,IA_pbc0,JA_pbc0,idum,Norb,IPARM,MSGLVL,temp,psi,info)

!       print *,dot_product(temp(:,1),psi(:,1))


!   end subroutine convert_psi_gaussnodes_to_ndoes






!   subroutine set_KohnSham_BC(H,S,color,Nn,IA,JA)
!     double precision,dimension(:),intent(inout) :: H,S
!     integer,dimension(:),intent(inout) :: color
!     integer,dimension(:),intent(inout) :: IA,JA
!     integer,intent(in) :: Nn

!     integer,allocatable :: i,ii,k

!     allocate(i,ii,k)


!     do i=1,Nn
!       if (color(i)==111) then
!          do k=IA(i),IA(i+1)-1
!             ii=JA(k)
!             if (ii/=i) then 
!                H(k)=0.0d0 
!                S(k)=0.0d0
!             else 
!               H(k)=S(k)! option 1 sa(p) (to avoid zero pivot for FEAST reduced system) or 0.0d0!!- here
!                !sb(p)=0.0d0   ! right option
!                !!sa(p)=0.0d0 ! does not work.... 
!                !!sb(p)=1.0d0 ! does not work....
!                !sa(p)=0.0d0 ! seems to work but less effective than first option
!             end if
!          end do
!       else
!          do k=IA(i),IA(i+1)-1
!             ii=JA(k)
!             if (color(ii)==111) then 
!               ! do jj=1,Nbc
!               !     if (BC(jj)==ii) matBC(i,jj)=A00(j)
!               ! enddo
!                H(k)=0.0d0
!                S(k)=0.0d0 
!             end if
!          end do
!       end if
!    end do

!    deallocate(i,ii,k)

!   end subroutine set_KohnSham_BC



!   subroutine set_HartreeFock_BC(H_dense,B_dense,color,Nn)
!     double precision,dimension(:,:),intent(inout) :: H_dense,B_dense
!     integer,dimension(:),intent(inout) :: color
!     integer,intent(in) :: Nn

!     integer,allocatable :: i,ii

!       allocate(i,ii)

!       do i=1,Nn
!         if (color(i)==111) then
!             do ii=1,Nn
!                 if (ii/=i) then
!                     H_dense(i,ii)=0.0d0
!                     B_dense(i,ii)=0.0d0
!                 else
!                     H_dense(i,ii)=B_dense(i,ii)
!                 end if
!             enddo
!         else
!             do ii=1,Nn
!                 if (color(ii)==111) then
!                     H_dense(i,ii)=0.0d0
!                     B_dense(i,ii)=0.0d0
!                 end if
!             enddo
!         end if
!       enddo

!       deallocate(i,ii)

!   end subroutine set_HartreeFock_BC



!   subroutine construct_NnToNg_pbc(Nee,Nquadrature,Nlocal)

!     integer,intent(in) :: Nee,Nquadrature,Nlocal
!     integer :: i,j,k,l,ii,neigh_size
!     complex(kind=(kind(1.0d0))) :: x,y
!     ! double precision, dimension(:), allocatable :: basis_function
!     complex(kind=(kind(1.0d0))),dimension(:),allocatable :: xy_AB

!     ! call gaussian_integral

!     ! allocate(basis_function(10))

!     y=cmplx(0.0d0,0.0d0,8)

!     if (Nlocal==10) then

!     do i=1,Nee
!         do j=1,Nquadrature
!             call basis_p2(gpoint(j,:))
!             do k=1,Nlocal
!                 x=cmplx(phi_p2(k),0.0d0,8)
!                 call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insert(ele_pbc(i,k))
!                 call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insertAB(ele_pbc(i,k),x,y)
!             enddo
!         enddo
!     enddo


!     neigh_size = 0
!     do i=1,Nee*Nquadrature
!         neigh_size=neigh_size+neigh_NnToNg_pbc(i)%size
!     enddo


!     allocate(xy_AB(1:2))

!     allocate(NnToNg_pbc(neigh_size))
!     allocate(NnToNg_IA_pbc(Nee*Nquadrature+1))
!     allocate(NnToNg_JA_pbc(neigh_size))
!     allocate(NnToNg_IA_pbc_pntrb(Nee*Nquadrature))
!     allocate(NnToNg_IA_pbc_pntre(Nee*Nquadrature))

!     ii=0
!     do i=1,Nee*Nquadrature
!         NnToNg_IA_pbc(i)=ii+1
!         do l=1,neigh_NnToNg_pbc(i)%size
!             ii=ii+1
!             NnToNg_JA_pbc(ii)=neigh_NnToNg_pbc(i)%get(l)
!             xy_AB=neigh_NnToNg_pbc(i)%getab(l)
!             NnToNg_pbc(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     NnToNg_IA_pbc(Nee*Nquadrature+1)=neigh_size+1

!     NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Nee*Nquadrature)
!     NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Nee*Nquadrature+1)


!   else if (Nlocal==20) then

!     do i=1,Nee
!         do j=1,Nquadrature
!             call basis_p3(gpoint(j,:))
!             do k=1,Nlocal
!                 x=cmplx(phi_p3(k),0.0d0,8)
!                 call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insert(ele_pbc(i,k))
!                 call neigh_NnToNg_pbc((i-1)*Nquadrature+j)%insertAB(ele_pbc(i,k),x,y)
!             enddo
!         enddo
!     enddo


!     neigh_size = 0
!     do i=1,Nee*Nquadrature
!         neigh_size=neigh_size+neigh_NnToNg_pbc(i)%size
!     enddo


!     allocate(xy_AB(1:2))

!     allocate(NnToNg_pbc(neigh_size))
!     allocate(NnToNg_IA_pbc(Nee*Nquadrature+1))
!     allocate(NnToNg_JA_pbc(neigh_size))
!     allocate(NnToNg_IA_pbc_pntrb(Nee*Nquadrature))
!     allocate(NnToNg_IA_pbc_pntre(Nee*Nquadrature))

!     ii=0
!     do i=1,Nee*Nquadrature
!         NnToNg_IA_pbc(i)=ii+1
!         do l=1,neigh_NnToNg_pbc(i)%size
!             ii=ii+1
!             NnToNg_JA_pbc(ii)=neigh_NnToNg_pbc(i)%get(l)
!             xy_AB=neigh_NnToNg_pbc(i)%getab(l)
!             NnToNg_pbc(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     NnToNg_IA_pbc(Nee*Nquadrature+1)=neigh_size+1

!     NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Nee*Nquadrature)
!     NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Nee*Nquadrature+1)


!   !   do i=1,Ne
!   !     do j=1,Nquadrature
!   !         call basis_p3(gpoint(j,:))
!   !         do k=1,Nlocal
!   !             x=cmplx(phi_p3(k),0.0d0,8)
!   !             call neigh_NnToNg((i-1)*Nquadrature+j)%insert(ele(i,k))
!   !             call neigh_NnToNg((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!   !         enddo
!   !     enddo
!   ! enddo


!   ! neigh_size = 0
!   ! do i=1,Ne*Nquadrature
!   !     neigh_size=neigh_size+neigh_NnToNg(i)%size
!   ! enddo


!   ! allocate(xy_AB(1:2))

!   ! allocate(NnToNg(neigh_size))
!   ! allocate(NnToNg_IA(Ne*Nquadrature+1))
!   ! allocate(NnToNg_JA(neigh_size))
!   ! allocate(NnToNg_IA_pntrb(Ne*Nquadrature))
!   ! allocate(NnToNg_IA_pntre(Ne*Nquadrature))

!   ! ii=0
!   ! do i=1,Ne*Nquadrature
!   !     NnToNg_IA(i)=ii+1
!   !     do l=1,neigh_NnToNg(i)%size
!   !         ii=ii+1
!   !         NnToNg_JA(ii)=neigh_NnToNg(i)%get(l)
!   !         xy_AB=neigh_NnToNg(i)%getab(l)
!   !         NnToNg(ii)=real(xy_AB(1))
!   !     enddo
!   ! enddo

!   ! NnToNg_IA(Ne*Nquadrature+1)=neigh_size+1

!   ! NnToNg_IA_pntrb=NnToNg_IA(1:Ne*Nquadrature)
!   ! NnToNg_IA_pntre=NnToNg_IA(2:Ne*Nquadrature+1)

! end if !!!! end p2/p3 selection


!     deallocate(xy_AB)
!     ! deallocate(basis_function)



! end subroutine construct_NnToNg_pbc



! subroutine construct_LinkedList_C_x(Ne,Nquadrature,Nlocal,ele,neigh_C,C,ic,jc)

!   integer,intent(in) :: Ne,Nquadrature,Nlocal
!   integer,dimension(:,:),intent(in) :: ele
!   type(LinkedList),dimension(:),allocatable,intent(out) :: neigh_C
!   double precision,dimension(:),allocatable,intent(out) :: C
!   integer,dimension(:),allocatable,intent(out) :: ic,jc

!   integer :: i,j,k,l,ii,nnzc
!   complex(kind=(kind(1.0d0))) :: x,y
!   ! double precision, dimension(:), allocatable :: basis_function
!   complex(kind=(kind(1.0d0))),dimension(:),allocatable :: xy_AB

!   ! call gaussian_integral

!   ! allocate(basis_function(10))

!   allocate(neigh_C(Ne*Nquadrature))

!   y=cmplx(0.0d0,0.0d0,8)

!   if (Nlocal==10) then

!   do i=1,Ne
!       do j=1,Nquadrature
!           call basis_p2(gpoint(j,:))
!           do k=1,Nlocal
!               x=cmplx(phi_p2(k),0.0d0,8)
!               call neigh_C((i-1)*Nquadrature+j)%insert(ele(i,k))
!               call neigh_C((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!           enddo
!       enddo
!   enddo


!   nnzc = 0
!   do i=1,Ne*Nquadrature
!       nnzc=nnzc+neigh_C(i)%size
!   enddo


!   allocate(xy_AB(1:2))

!   allocate(C(nnzc))
!   allocate(ic(Ne*Nquadrature+1))
!   allocate(jc(nnzc))
!   ! allocate(NnToNg_IA_pbc_pntrb(Ne*Nquadrature))
!   ! allocate(NnToNg_IA_pbc_pntre(Ne*Nquadrature))

!   ii=0
!   do i=1,Ne*Nquadrature
!       ic(i)=ii+1
!       do l=1,neigh_C(i)%size
!           ii=ii+1
!           jc(ii)=neigh_C(i)%get(l)
!           xy_AB=neigh_C(i)%getab(l)
!           C(ii)=real(xy_AB(1))
!       enddo
!   enddo

!   ic(Ne*Nquadrature+1)=nnzc+1

!   ! NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Ne*Nquadrature)
!   ! NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Ne*Nquadrature+1)


! else if (Nlocal==20) then

!   do i=1,Ne
!       do j=1,Nquadrature
!           call basis_p3(gpoint(j,:))
!           do k=1,Nlocal
!               x=cmplx(phi_p3(k),0.0d0,8)
!               call neigh_C((i-1)*Nquadrature+j)%insert(ele(i,k))
!               call neigh_C((i-1)*Nquadrature+j)%insertAB(ele(i,k),x,y)
!           enddo
!       enddo
!   enddo


!   nnzc = 0
!   do i=1,Ne*Nquadrature
!       nnzc=nnzc+neigh_C(i)%size
!   enddo


!   allocate(xy_AB(1:2))

!   allocate(C(nnzc))
!   allocate(ic(Ne*Nquadrature+1))
!   allocate(jc(nnzc))
!   ! allocate(NnToNg_IA_pbc_pntrb(Ne*Nquadrature))
!   ! allocate(NnToNg_IA_pbc_pntre(Ne*Nquadrature))

!   ii=0
!   do i=1,Ne*Nquadrature
!       ic(i)=ii+1
!       do l=1,neigh_C(i)%size
!           ii=ii+1
!           jc(ii)=neigh_C(i)%get(l)
!           xy_AB=neigh_C(i)%getab(l)
!           C(ii)=real(xy_AB(1))
!       enddo
!   enddo

!   ic(Ne*Nquadrature+1)=nnzc+1

!   ! NnToNg_IA_pbc_pntrb=NnToNg_IA_pbc(1:Ne*Nquadrature)
!   ! NnToNg_IA_pbc_pntre=NnToNg_IA_pbc(2:Ne*Nquadrature+1)


! end if !!!! end p2/p3 selection


!   deallocate(xy_AB)
!   ! deallocate(basis_function)



! end subroutine construct_LinkedList_C_x





! subroutine is_point_in_tetrahedron(p1,p2,p3,p4,p,inside,u,info,tol)
!     double precision, intent(in)  :: p1(3), p2(3), p3(3), p4(3), p(3)
!     logical,  intent(out) :: inside
!     double precision, intent(out) :: u(4)
!     integer,  intent(out) :: info
!     double precision, intent(in), optional :: tol

!     double precision :: A(4,4), b(4), eps, scaleA
!     integer  :: ipiv(4), info_lapack
!     integer  :: i

!     ! Build A and b: rows are [x; y; z; 1]
!     A(1,1)=p1(1); A(1,2)=p2(1); A(1,3)=p3(1); A(1,4)=p4(1)
!     A(2,1)=p1(2); A(2,2)=p2(2); A(2,3)=p3(2); A(2,4)=p4(2)
!     A(3,1)=p1(3); A(3,2)=p2(3); A(3,3)=p3(3); A(3,4)=p4(3)
!     ! A(4,1)=1.0_dp; A(4,2)=1.0_dp; A(4,3)=1.0_dp; A(4,4)=1.0_dp
!     A(4, :) = 1.0d0

!     b(1)=p(1); b(2)=p(2); b(3)=p(3); b(4)=1.0d0

!     ! Solve A u = b using LAPACK DGESV (overwrites A and b)
!     call dgesv(4, 1, A, 4, ipiv, b, 4, info_lapack)
!     info = info_lapack

!     if (info /= 0) then
!       ! Singular/ill-posed system: treat as outside and return NaNs for u
!       inside = .false.
!       u = [ (0.0d0/0.0d0, i=1,4) ]  ! NaNs
!       return
!     endif

!     u = b  ! solution is in b

!     ! Scale-aware tolerance: default tied to matrix magnitude & machine eps
!     scaleA = max(1.0d0, maxval(abs(A)))
!     if (present(tol)) then
!       eps = tol
!     else
!       eps = 1.0d3*epsilon(1.0d0)*scaleA
!     endif

!     ! Check sum(u) ~ 1 and each u in [-eps, 1+eps]
!     if (abs(sum(u) - 1.0d0) <= 10.0d0*eps) then
!       inside = .true.
!       do i=1,4
!           if (u(i) < -eps .or. u(i) > 1.0d0 + eps) then
!           ! if (u(i) < 0.0d0 .or. u(i) > 1.0d0) then
!             inside = .false.
!             exit
!           end if
!       end do
!     else
!       inside = .false.
!     end if

!     ! IF (ALL(u >= -eps)) THEN
!     !     inside = .TRUE.
!     ! ELSE
!     !     inside = .FALSE.
!     ! END IF
! end subroutine is_point_in_tetrahedron



! subroutine mesh_mapping(Nnn,Nee_x1,Nee_x2,Nlocal,Mapping_x1,im_x1,jm_x1,Mapping_x2,im_x2,jm_x2)
!   integer,intent(in) :: Nnn,Nee_x1,Nee_x2,Nlocal
!   double precision,dimension(:),allocatable,intent(out) :: Mapping_x1,Mapping_x2
!   integer,dimension(:),allocatable,intent(out) :: im_x1,im_x2
!   integer,dimension(:),allocatable,intent(out) :: jm_x1,jm_x2

!   integer :: i,ii,j,k,l
!   double precision,dimension(:),allocatable :: u
!   double precision,dimension(:,:),allocatable :: gpoint_x1,gpoint_x2
!   integer,dimension(:),allocatable :: ele_x1_idx,ele_x2_idx
!   logical :: is_inside
!   integer :: info

!   type(LinkedList),dimension(:),allocatable :: neigh_Mapping_x1,neigh_Mapping_x2

!   integer :: nnzm_x1,nnzm_x2
!   complex(kind=(kind(1.0d0))) :: x,y
!   ! double precision, dimension(:), allocatable :: basis_function
!   complex(kind=(kind(1.0d0))),dimension(:),allocatable :: xy_AB

!   allocate(u(4))

!   allocate(gpoint_x1(Nnn,3),gpoint_x2(Nnn,3))
!   allocate(ele_x1_idx(Nnn),ele_x2_idx(Nnn))
!   j=0
!   do i=1,Nnn
!       ! if (color2(i)/=111) then
!           do ii=1,Nee_x1

!               call is_point_in_tetrahedron(point_x1(ele_x1(ii,1),:),point_x1(ele_x1(ii,2),:)&
!               ,point_x1(ele_x1(ii,3),:),point_x1(ele_x1(ii,4),:),point(i,:),is_inside,u,info,5.0d-7)

!               if (is_inside) then
!                   j=j+1
!                   gpoint_x1(i,:)=(/u(2),u(3),u(4)/)
!                   ele_x1_idx(i)=ii
!               end if

!           enddo
!       ! end if
!   enddo

!   print *,j


!   j=0
!   do i=1,Nnn
!       ! if (color2(i)/=111) then
!           do ii=1,Nee_x2

!               call is_point_in_tetrahedron(point_x2(ele_x2(ii,1),:),point_x2(ele_x2(ii,2),:)&
!               ,point_x2(ele_x2(ii,3),:),point_x2(ele_x2(ii,4),:),point(i,:),is_inside,u,info,5.0d-7)

!               if (is_inside) then
!                   j=j+1
!                   gpoint_x2(i,:)=(/u(2),u(3),u(4)/)
!                   ele_x2_idx(i)=ii
!               end if

!           enddo
!       ! end if
!   enddo

!   print *,j





!   if (Nlocal==10) then

!     y=cmplx(0.0d0,0.0d0,8)

!     allocate(neigh_Mapping_x1(Nnn),neigh_Mapping_x2(Nnn))

!     print *,'toto'

!     do i=1,Nnn
!         call basis_p2(gpoint_x1(i,:))
!         ! print *,'toto'
!         do k=1,Nlocal
!             x=cmplx(phi_p2(k),0.0d0,8)
!             ! print *,'toto'
!             call neigh_Mapping_x1(i)%insert(ele_x1(ele_x1_idx(i),k))
!             ! print *,'toto'
!             call neigh_Mapping_x1(i)%insertAB(ele_x1(ele_x1_idx(i),k),x,y)
!         enddo
!     enddo

!     print *,'toto'


!     do i=1,Nnn
!         call basis_p2(gpoint_x2(i,:))
!         do k=1,Nlocal
!             x=cmplx(phi_p2(k),0.0d0,8)
!             call neigh_Mapping_x2(i)%insert(ele_x2(ele_x2_idx(i),k))
!             call neigh_Mapping_x2(i)%insertAB(ele_x2(ele_x2_idx(i),k),x,y)
!         enddo
!     enddo



!     nnzm_x1 = 0
!     do i=1,Nnn
!         nnzm_x1=nnzm_x1+neigh_Mapping_x1(i)%size
!     enddo

!     print *,nnzm_x1

!     nnzm_x2 = 0
!     do i=1,Nnn
!         nnzm_x2=nnzm_x2+neigh_Mapping_x2(i)%size
!     enddo

!     print *,nnzm_x2


!     allocate(xy_AB(1:2))

!     allocate(Mapping_x1(nnzm_x1))
!     allocate(im_x1(Nnn+1))
!     allocate(jm_x1(nnzm_x1))

!     ii=0
!     do i=1,Nnn
!         im_x1(i)=ii+1
!         do l=1,neigh_Mapping_x1(i)%size
!             ii=ii+1
!             jm_x1(ii)=neigh_Mapping_x1(i)%get(l)
!             xy_AB=neigh_Mapping_x1(i)%getab(l)
!             Mapping_x1(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     im_x1(Nnn+1)=nnzm_x1+1



!     allocate(Mapping_x2(nnzm_x2))
!     allocate(im_x2(Nnn+1))
!     allocate(jm_x2(nnzm_x2))

!     ii=0
!     do i=1,Nnn
!         im_x2(i)=ii+1
!         do l=1,neigh_Mapping_x2(i)%size
!             ii=ii+1
!             jm_x2(ii)=neigh_Mapping_x2(i)%get(l)
!             xy_AB=neigh_Mapping_x2(i)%getab(l)
!             Mapping_x2(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     im_x2(Nnn+1)=nnzm_x2+1

!   else if (Nlocal==20) then


!     y=cmplx(0.0d0,0.0d0,8)

!     allocate(neigh_Mapping_x1(Nnn),neigh_Mapping_x2(Nnn))

!     do i=1,Nnn
!         call basis_p3(gpoint_x1(i,:))
!         do k=1,Nlocal
!             x=cmplx(phi_p3(k),0.0d0,8)
!             call neigh_Mapping_x1(i)%insert(ele_x1(ele_x1_idx(i),k))
!             call neigh_Mapping_x1(i)%insertAB(ele_x1(ele_x1_idx(i),k),x,y)
!         enddo
!     enddo

!     do i=1,Nnn
!         call basis_p3(gpoint_x2(i,:))
!         do k=1,Nlocal
!             x=cmplx(phi_p3(k),0.0d0,8)
!             call neigh_Mapping_x2(i)%insert(ele_x2(ele_x2_idx(i),k))
!             call neigh_Mapping_x2(i)%insertAB(ele_x2(ele_x2_idx(i),k),x,y)
!         enddo
!     enddo



!     nnzm_x1 = 0
!     do i=1,Nnn
!         nnzm_x1=nnzm_x1+neigh_Mapping_x1(i)%size
!     enddo

!     print *,nnzm_x1

!     nnzm_x2 = 0
!     do i=1,Nnn
!         nnzm_x2=nnzm_x2+neigh_Mapping_x2(i)%size
!     enddo

!     print *,nnzm_x2


!     allocate(xy_AB(1:2))

!     allocate(Mapping_x1(nnzm_x1))
!     allocate(im_x1(Nnn+1))
!     allocate(jm_x1(nnzm_x1))

!     ii=0
!     do i=1,Nnn
!         im_x1(i)=ii+1
!         do l=1,neigh_Mapping_x1(i)%size
!             ii=ii+1
!             jm_x1(ii)=neigh_Mapping_x1(i)%get(l)
!             xy_AB=neigh_Mapping_x1(i)%getab(l)
!             Mapping_x1(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     im_x1(Nnn+1)=nnzm_x1+1



!     allocate(Mapping_x2(nnzm_x2))
!     allocate(im_x2(Nnn+1))
!     allocate(jm_x2(nnzm_x2))

!     ii=0
!     do i=1,Nnn
!         im_x2(i)=ii+1
!         do l=1,neigh_Mapping_x2(i)%size
!             ii=ii+1
!             jm_x2(ii)=neigh_Mapping_x2(i)%get(l)
!             xy_AB=neigh_Mapping_x2(i)%getab(l)
!             Mapping_x2(ii)=dble(xy_AB(1))
!         enddo
!     enddo

!     im_x2(Nnn+1)=nnzm_x2+1

!   end if

! end subroutine mesh_mapping


! subroutine pxyz_g_Rn_interpolation(Ne,Nee,Nquadrature,Nl,point,pxyz_g_Rn,gpoint_Rn,ele_Rn_idx)
!     integer,intent(in) :: Ne,Nee,Nquadrature
!     integer,dimension(:),intent(in) :: Nl
!     double precision,dimension(:,:),intent(in) :: point
!     double precision,dimension(:,:,:),intent(in) :: pxyz_g_Rn
!     double precision,dimension(:,:,:),intent(inout) :: gpoint_Rn
!     integer,dimension(:,:),intent(inout) :: ele_Rn_idx

!     integer :: kk, j1, j2, i, ie, nin
!     logical :: is_inside
!     double precision,dimension(:),allocatable :: u
!     integer :: info

!     allocate(u(4))

!     kk  = 0
!     do j1 = -Nl(1), Nl(1)
!         do j2 = -Nl(2), Nl(2)
    
!             kk  = kk + 1
!             nin = 0
    
!             !$omp parallel do default(shared) private(i,ie,is_inside,u,info) reduction(+:nin) schedule(static)
!             do i  = 1, Nee*Nquadrature
!                 do ie = 1, Ne
!                     call is_point_in_tetrahedron( &
!                         point(ele(ie,1),:), point(ele(ie,2),:), &
!                         point(ele(ie,3),:), point(ele(ie,4),:), &
!                         pxyz_g_Rn(i,:,kk), is_inside, u, info, 5.0d-7)
    
!                     if (is_inside) then
!                         nin = nin + 1
!                         gpoint_Rn(i,:,kk) = (/u(2), u(3), u(4)/)
!                         ele_Rn_idx(i,kk)  = ie
!                     end if
!                 end do
!             end do
!             !$omp end parallel do
    
!             print *, nin
    
!         end do
!     end do

! end subroutine pxyz_g_Rn_interpolation


! ! subroutine pxyz_g_Rn_psi_interpolation(Ne,Nee,Nquadrature,Nlocal,Norb_total,Nl,gpoint_Rn,ele_Rn_idx,ele,psi_GW,psi_GW_Rn)
! !   integer,intent(in) :: Ne,Nee,Nquadrature,Nlocal,Norb_total
! !   integer,dimension(:),intent(in) :: Nl
! !   double precision,dimension(:,:,:),intent(in) :: gpoint_Rn
! !   integer,dimension(:,:),intent(in) :: ele_Rn_idx
! !   integer,dimension(:,:),intent(in) :: ele
! !   double precision,dimension(:,:),intent(in) :: psi_GW
! !   double precision,dimension(:,:,:),intent(inout) :: psi_GW_Rn

! !   integer :: i,j,k,kk,l,j1,j2

! !   if (Nlocal==10) then

! !       psi_GW_Rn=0.0d0
! !       kk=0
! !       do j=-Nl(1),Nl(1),1
! !           do ii=-Nl(2),Nl(2),1
! !               kk=kk+1

! !               do k=1,Norb_total
! !                   do i=1,Nee*Nquadrature
! !                       call basis_p2(gpoint_Rn(i,:,kk))
! !                       do l=1,Nlocal
! !                           psi_GW_Rn(i,k,kk)=psi_GW_Rn(i,k,kk)+psi_GW(ele(ele_Rn_idx(i),l),k)*phi_p2(l)
! !                       enddo
! !                   enddo
! !               enddo

! !           enddo
! !       enddo


! !   else if (Nlocal==20) then

! !       psi_GW_Rn=0.0d0
! !       kk=0
! !       do j=-Nl(1),Nl(1),1
! !           do ii=-Nl(2),Nl(2),1
! !               kk=kk+1

! !               do k=1,Norb_total
! !                   do i=1,Nee*Nquadrature
! !                       call basis_p3(gpoint_Rn(i,:,kk))
! !                       do l=1,Nlocal
! !                           psi_GW_Rn(i,k,kk)=psi_GW_Rn(i,k,kk)+psi_GW(ele(ele_Rn_idx(i),l),k)*phi_p3(l)
! !                       enddo
! !                   enddo
! !               enddo
              
! !           enddo
! !       enddo

! !   end if

! ! end subroutine pxyz_g_Rn_psi_interpolation



! ! subroutine pxyz_g_Rn_psi_interpolation(Ne,Nee,Nquadrature,Nlocal,Norb_total,Nl,gpoint_Rn,ele_Rn_idx,ele,psi_GW,psi_GW_Rn)
! !     ! use iso_fortran_env, only: dp => real64
! !     implicit none
! !     integer,               intent(in)    :: Ne, Nee, Nquadrature, Nlocal, Norb_total
! !     integer, dimension(:), intent(in)    :: Nl          ! size >= 2, Nl(1), Nl(2)
! !     double precision,dimension(:,:,:),intent(in) :: gpoint_Rn   ! (Nee*Nquadrature, 3, Nk)
! !     integer,dimension(:),   intent(in)   :: ele_Rn_idx  ! element index per quadrature pt
! !     integer,dimension(:,:), intent(in)   :: ele         ! (Ne, Nlocal)
! !     double precision,dimension(:,:),intent(in)   :: psi_GW      ! (Nnodes, Norb_total)
! !     double precision,dimension(:,:,:),intent(inout) :: psi_GW_Rn ! (Nee*Nquadrature,Norb_total,Nk)

! !     integer :: i,j,ii,k,l,kk
! !     integer :: j_idx, ii_idx
! !     integer :: nJ, nI
! !     integer :: node
! !     double precision :: c

! !     ! IMPORTANT:
! !     ! Ensure phi_p2 / phi_p3 are thread-local:
! !     !   - Either change basis_p2/basis_p3 to take/return local arrays, or
! !     !   - Declare them THREADPRIVATE in the module where they are defined:
! !     !       real(dp) :: phi_p2(10), phi_p3(20)
! !     !       !$omp threadprivate(phi_p2, phi_p3)

! !     ! number of j,ii points per direction
! !     nJ = 2*Nl(1) + 1
! !     nI = 2*Nl(2) + 1

! !     ! Reset output (can also parallelize this with OpenMP if very large)
! !     psi_GW_Rn = 0.0d0

! !     if (Nlocal == 10) then

! !         !$omp parallel do collapse(3) schedule(static) default(shared)                       &
! !         !$omp private(j,ii,j_idx,ii_idx,kk,i,l,k,node,c)
! !         do j = -Nl(1), Nl(1)
! !         do ii = -Nl(2), Nl(2)

! !             ! Map (j,ii) -> kk in [1 .. nJ*nI]
! !             j_idx  = j  + Nl(1) + 1      ! 1..nJ
! !             ii_idx = ii + Nl(2) + 1      ! 1..nI
! !             kk     = (j_idx-1)*nI + ii_idx

! !             do i = 1, Nee*Nquadrature
! !                 ! basis at this quadrature point: fills thread-local phi_p2(1:Nlocal)
! !                 call basis_p2(gpoint_Rn(i,1:3,kk))
! !                 do l = 1, Nlocal
! !                     node = ele(ele_Rn_idx(i), l)
! !                     c    = phi_p2(l)
! !                     ! accumulate over orbitals, vectorizable in k
! !                     do k = 1, Norb_total
! !                     psi_GW_Rn(i,k,kk) = psi_GW_Rn(i,k,kk) + c * psi_GW(node,k)
! !                     end do
! !                 end do

! !             end do

! !         end do
! !         end do
! !         !$omp end parallel do

! !     else if (Nlocal == 20) then

! !         !$omp parallel do collapse(3) schedule(static) default(shared)                       &
! !         !$omp private(j,ii,j_idx,ii_idx,kk,i,l,k,node,c)
! !         do j = -Nl(1), Nl(1)
! !         do ii = -Nl(2), Nl(2)

! !             j_idx  = j  + Nl(1) + 1
! !             ii_idx = ii + Nl(2) + 1
! !             kk     = (j_idx-1)*nI + ii_idx

! !             do i = 1, Nee*Nquadrature
! !                 call basis_p3(gpoint_Rn(i,1:3,kk))   ! fills phi_p3(1:Nlocal)
! !                 do l = 1, Nlocal
! !                     node = ele(ele_Rn_idx(i), l)
! !                     c    = phi_p3(l)
! !                     do k = 1, Norb_total
! !                     psi_GW_Rn(i,k,kk) = psi_GW_Rn(i,k,kk) + c * psi_GW(node,k)
! !                     end do
! !                 end do

! !             end do

! !         end do
! !         end do
! !         !$omp end parallel do

! !     end if

! ! end subroutine pxyz_g_Rn_psi_interpolation



! subroutine pxyz_g_Rn_psi_interpolation(Ne,Nee,Nquadrature,Nlocal,Norb_total,Nl,gpoint_Rn,ele_Rn_idx,ele,psi_GW,psi_GW_Rn)
! ! use iso_fortran_env, only: dp => real64
! implicit none
! integer,               intent(in)    :: Ne,Nee,Nquadrature,Nlocal,Norb_total
! integer, dimension(:), intent(in)    :: Nl
! double precision,dimension(:,:,:),intent(in) :: gpoint_Rn     ! (Nee*Nquadrature,3,Nk)
! integer,dimension(:,:),   intent(in)   :: ele_Rn_idx    ! (Nee*Nquadrature)
! integer,dimension(:,:), intent(in)   :: ele           ! (Ne,Nlocal)
! double precision,dimension(:,:),intent(in)   :: psi_GW        ! (Nnodes,Norb_total)
! double precision,dimension(:,:,:),intent(inout) :: psi_GW_Rn  ! (Nee*Nq,Norb_total,Nk)

! integer :: i,j,ii,k,kk,l
! integer :: j_idx, ii_idx
! integer :: nJ, nI
! integer :: node
! double precision :: c

! ! phi_p2 / phi_p3 MUST be thread-local.
! ! E.g. in the module where they are defined:
! !   real(dp) :: phi_p2(10), phi_p3(20)
! !   !$omp threadprivate(phi_p2, phi_p3)

! nJ = 2*Nl(1) + 1      ! number of j-values
! nI = 2*Nl(2) + 1      ! number of ii-values

! psi_GW_Rn = 0.0d0

! if (Nlocal == 10) then

!     ! !$omp parallel default(shared) private(j,ii,j_idx,ii_idx,kk,i,l,k,node,c)
!     ! !$omp do collapse(2) schedule(static)
!     do j  = -Nl(1), Nl(1)
!     do ii = -Nl(2), Nl(2)

!         j_idx  = j  + Nl(1) + 1      ! 1..nJ
!         ii_idx = ii + Nl(2) + 1      ! 1..nI
!         kk     = (j_idx-1)*nI + ii_idx   ! 1..nJ*nI

!         do i = 1, Nee*Nquadrature
!             ! basis at this quadrature point (thread-local phi_p2)
!             call basis_p2(gpoint_Rn(i,1:3,kk))

!             do l = 1, Nlocal
!                 node = ele(ele_Rn_idx(i,kk), l)
!                 c    = phi_p2(l)
!                 do k = 1, Norb_total
!                   psi_GW_Rn(i,k,kk) = psi_GW_Rn(i,k,kk) + c*psi_GW(node,k)
!                 end do
!             end do

!         end do

!     end do
!     end do
!     ! !$omp end do
!     ! !$omp end parallel

! else if (Nlocal == 20) then

!     ! !$omp parallel default(shared) private(j,ii,j_idx,ii_idx,kk,i,l,k,node,c)
!     ! !$omp do collapse(2) schedule(static)
!     do j  = -Nl(1), Nl(1)
!     do ii = -Nl(2), Nl(2)

!         j_idx  = j  + Nl(1) + 1
!         ii_idx = ii + Nl(2) + 1
!         kk     = (j_idx-1)*nI + ii_idx

!         do i = 1, Nee*Nquadrature
!             call basis_p3(gpoint_Rn(i,1:3,kk))   ! fills phi_p3

!             do l = 1, Nlocal
!                 node = ele(ele_Rn_idx(i,kk), l)
!                 c    = phi_p3(l)
!                 do k = 1, Norb_total
!                     psi_GW_Rn(i,k,kk) = psi_GW_Rn(i,k,kk) + c*psi_GW(node,k)
!                 end do
!             end do

!         end do

!     end do
!     end do
!     ! !$omp end do
!     ! !$omp end parallel

! end if

! end subroutine pxyz_g_Rn_psi_interpolation




end module basisfunctions
