program main
    implicit none

    ! Input
    character(len=100) :: fname
    logical :: exists
    integer :: out,I,J,K,K_tot,G,M,BCL,BCR,BCH,maxinner,maxouter
    real(8) :: h,toli,tolo,div
    integer, allocatable :: material(:,:)
    real(8), allocatable :: mu(:),eta(:),w(:)
    real(8), allocatable :: SigmaT(:,:),SigmaA(:,:),nuSigmaF(:,:),Sigma1_2(:,:),source(:,:)

    ! Mesh
    integer :: nt,nv,ne
    integer, allocatable :: cell_id(:,:),cell_row(:),cell_col(:),cell_mat(:),updown(:)
    integer, allocatable :: vertex(:,:),neighbor(:,:),neighbor_face(:,:)
    integer, allocatable :: face_edge(:,:),edge_node(:,:),bc_face(:,:)
    real(8), allocatable :: xnode(:),ynode(:),xc(:),yc(:),area(:),norm_x(:,:),norm_y(:,:)

    fname = '../Input/base_input.txt'
    inquire(file=fname,exist=exists)
    if (.not. exists) stop 'Input file not found'

    out = 10
    open(out,file='output.txt',status='replace')
    write(out,'(a)') 'MNE  |  2-D triangular mesh transport'
    write(out,'(a,a)') 'Input file  ',trim(fname)
    write(out,'(a)') repeat('=',99)

    call read_input(fname,out,I,J,K,G,M,h,BCL,BCR,BCH,mu,eta,w,SigmaT,SigmaA,nuSigmaF,Sigma1_2,source, &
                    material,toli,tolo,div,maxinner,maxouter,K_tot)

    call meshmap(I,J,material,h,nt,nv,ne,cell_id,cell_row,cell_col,cell_mat,updown,vertex,xnode,ynode, &
                 neighbor,neighbor_face,face_edge,edge_node,bc_face,xc,yc,area,norm_x,norm_y)

    call echo()
    close(out)

contains
    include 'read_input.f90'
    include 'hexsncon.f90'
    include 'meshmap.f90'
    include 'echo.f90'
end program main
