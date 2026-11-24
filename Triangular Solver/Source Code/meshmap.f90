subroutine meshmap(I,J,material,h,nt,nv,ne, &
                   cell_id,cell_row,cell_col,cell_mat,updown,vertex,xnode,ynode, &
                   neighbor,neighbor_face,face_edge,edge_node,bc_face,xc,yc,area,norm_x,norm_y)
implicit none
!Input
integer, intent(in) :: I                    ! Number of rows in the triangular material map
integer, intent(in) :: J                    ! Number of columns in the padded material map
integer, intent(in) :: material(I,J)        ! Material identification number at each map position
real(8), intent(in) :: h                    ! Side length of each equilateral triangle
!Output
integer, intent(out) :: nt                             ! Total number of active triangular cells
integer, intent(out) :: nv                             ! Total number of unique vertices
integer, intent(out) :: ne                             ! Total number of unique edges
integer, allocatable, intent(out) :: cell_id(:,:)      ! Global triangle number at material map position (ii,jj); zero if inactive
integer, allocatable, intent(out) :: cell_row(:)       ! Material map row index of each triangle
integer, allocatable, intent(out) :: cell_col(:)       ! Material map column index of each triangle
integer, allocatable, intent(out) :: cell_mat(:)       ! Material identification number assigned to each triangle
integer, allocatable, intent(out) :: updown(:)         ! Triangle orientation: 1 = upward, 2 = downward
integer, allocatable, intent(out) :: vertex(:,:)       ! Global vertex number for each local vertex (v,t)
real(8), allocatable, intent(out) :: xnode(:)          ! Physical x-coordinate of each global vertex
real(8), allocatable, intent(out) :: ynode(:)          ! Physical y-coordinate of each global vertex
integer, allocatable, intent(out) :: neighbor(:,:)     ! Global triangle number across each face; zero at boundary
integer, allocatable, intent(out) :: neighbor_face(:,:)! Local face number of the neighboring triangle; zero at boundary
integer, allocatable, intent(out) :: face_edge(:,:)    ! Global edge number corresponding to each triangle face
integer, allocatable, intent(out) :: edge_node(:,:)    ! Global vertex numbers of the two endpoints of each edge
integer, allocatable, intent(out) :: bc_face(:,:)      ! Boundary orientation identifier; zero for interior faces
real(8), allocatable, intent(out) :: xc(:)             ! Physical x-coordinate of each triangle centroid
real(8), allocatable, intent(out) :: yc(:)             ! Physical y-coordinate of each triangle centroid
real(8), allocatable, intent(out) :: area(:)           ! Area of each triangular cell
real(8), allocatable, intent(out) :: norm_x(:,:)       ! X-component of outward face normal multiplied by face length
real(8), allocatable, intent(out) :: norm_y(:,:)       ! Y-component of outward face normal multiplied by face length
!Locals
integer :: ii                          ! Current row index in the material or vertex lattice
integer :: jj                          ! Current column index in the material map
integer :: t                           ! Global index of the current triangle
integer :: v                           ! Local vertex index within a triangle (1 to 3)
integer :: f                           ! Local face index within a triangle (1 to 3)
integer :: k                           ! Horizontal vertex lattice index (0 to J+1)
integer :: n                           ! Global vertex number at the current lattice position
integer :: n1                          ! Global vertex number of the first edge endpoint
integer :: n2                          ! Global vertex number of the second edge endpoint
integer :: a                           ! Local index of the first vertex forming a face
integer :: b                           ! Local index of the second vertex forming a face
integer :: temp                        ! Temporary integer used to sort the edge endpoint numbers
integer :: t2                          ! Global triangle number of the neighboring triangle
integer :: f2                          ! Corresponding local face number in the neighboring triangle
integer :: e                           ! Global edge number being assigned
integer, allocatable :: ix(:,:)        ! Horizontal lattice index of each local triangle vertex
integer, allocatable :: iy(:,:)        ! Vertical lattice index of each local triangle vertex
integer, allocatable :: node_id(:,:)   ! Mapping from vertex lattice position to global vertex number
real(8) :: Htri                        ! Height of an equilateral triangle: sqrt(3)*h/2
real(8) :: x1                          ! X-coordinate of local vertex 1
real(8) :: y1                          ! Y-coordinate of local vertex 1
real(8) :: x2                          ! X-coordinate of local vertex 2
real(8) :: y2                          ! Y-coordinate of local vertex 2
real(8) :: x3                          ! X-coordinate of local vertex 3
real(8) :: y3                          ! Y-coordinate of local vertex 3

!Isolate triangles from rectangular material input
nt=0
do ii=1,I
    do jj=1,J
        if (material(ii,jj)>0) then
            nt=nt+1
        endif
    enddo
enddo

!Allocate all arrays based on # of triangles in input
allocate(cell_id(I,J),cell_row(nt),cell_col(nt),cell_mat(nt))
allocate(updown(nt),vertex(3,nt),ix(3,nt),iy(3,nt))
allocate(node_id(1:I+1,0:J+1))
allocate(neighbor(3,nt),neighbor_face(3,nt))
allocate(face_edge(3,nt),bc_face(3,nt))
allocate(xc(nt),yc(nt),area(nt))
allocate(norm_x(3,nt),norm_y(3,nt))
cell_id=0
node_id=0
neighbor=0
neighbor_face=0
face_edge=0
bc_face=0

!Assign indexes to triangles: start from bottom left and end at top right
!We map the triangle index onto the row/column x and y.
!Index ii represents row that goes through center of each triangle
t=0
do ii=1,I
    do jj=1,J
        if (material(ii,jj)<=0) cycle                !skip the nonexistent material marked by 0 in input
        t=t+1
        cell_id(ii,jj)=t                             !Mapping triangle id to cartesian indexes
        cell_row(t)=ii
        cell_col(t)=jj
        cell_mat(t)=material(ii,jj)
    enddo
enddo


!Based on input, infer triangle orientation (upward/downward)
do t=1,nt
    ii=cell_row(t)
    jj=cell_col(t)
    if (2*((jj+I-ii)/2)/=jj+I-ii) then
        !Upward triangle if(ii+I-jj) is odd, since integers /2 will produce some rounding it will not equal orig
        !Assign row and column indexes to the vertices (refer to map below)
        updown(t)=1                  !Triangle
        ix(1,t)=jj-1                 !                   jj-1   jj  jj+1
        iy(1,t)=ii+1                 !           ii             3
        ix(2,t)=jj+1                 !                        /   \
        iy(2,t)=ii+1                 !                       /     \
        ix(3,t)=jj                   !                      /       \
        iy(3,t)=ii                   !           ii+1      1---------2
    else
        !Downward triangle
        updown(t)=2                  !Triangle           jj-1   jj   jj+1      
        ix(1,t)=jj+1                   !
        iy(1,t)=ii                   !            ii       2---------1       
        ix(2,t)=jj-1                 !                      \       / 
        iy(2,t)=ii                   !                       \     /
        ix(3,t)=jj                   !                        \   /
        iy(3,t)=ii+1                 !           ii+1           3
    endif

    !Identifies a vertice at a lattice position. In other words, by entering -1 into array it specific that at this 
    !row/column index there exists a vertex.
    do v=1,3
        node_id(iy(v,t),ix(v,t))=-1
    enddo

enddo

! Assign Global Vertices - each vertix get its own unique number. 
! k is the vertex column index
!Inverted notation ii represents rows aligning with base of each triangle, therefore it goes to I+1
nv=0
do ii=1,I+1
    do k=0,J+1
        if (node_id(ii,k)/=-1) cycle
        nv=nv+1
        node_id(ii,k)=nv
    enddo
enddo
allocate(xnode(nv),ynode(nv))

! Map the vertices onto x y coordinates using height of triangles
Htri=sqrt(3.0d0)*h/2.0d0
do ii=1,I+1
    do k=0,J+1
        n=node_id(ii,k)
        if (n==0) cycle
        xnode(n)=0.5d0*h*k
        ynode(n)=Htri*(I+1-ii)
    enddo
enddo

!We ask whether we want vertex 1,2,3 of specific triangle and it gives the global number of that vertex.
do t=1,nt
    do v=1,3
        vertex(v,t)=node_id(iy(v,t),ix(v,t)) !global # variable
    enddo
enddo

!Document the neighboring triangles of the triangle we are in (if we cross specific face, what neighboring triangle are we in?)
!Each face is opposite the vertex of the same local number
do t=1,nt
    ii=cell_row(t)
    jj=cell_col(t)

    if (updown(t)==1) then
        !Face 1: negative slope
        !Neighbor: same row, to the right
        if (jj<J) then
            neighbor(1,t)=cell_id(ii,jj+1)
        endif
        !Face 2: positive slope
        !Neighbor: same row, to the left
        if (jj>1) then
            neighbor(2,t)=cell_id(ii,jj-1)
        endif
        !Face 3: horizontal slope
        !Neighbor: below
        if (ii<I) then
            neighbor(3,t)=cell_id(ii+1,jj)
        endif

    else
        !Face 1: negative slope
        !Neighbor: same row, to the left
        if (jj>1) then
            neighbor(1,t)=cell_id(ii,jj-1)
        endif
        !Face 2: positive slope
        !Neighbor: same row, to the right
        if (jj<J) then
            neighbor(2,t)=cell_id(ii,jj+1)
        endif
        !Face 3: horizontal slope
        !Neighbor: above
        if (ii>1) then
            neighbor(3,t)=cell_id(ii-1,jj)
        endif
    endif

    do f=1,3
        if (neighbor(f,t)>0) then
            neighbor_face(f,t)=f
        endif
    enddo
enddo

!Count unique edges
ne=0
do t=1,nt
    do f=1,3
        t2=neighbor(f,t)                  !t2==0 is external edge
        if (t2==0 .or. t2>t) then         !t2>t means t has a neighbor and we number the edge
            ne=ne+1                       !by taking number of lower value t
        endif
    enddo
enddo

allocate(edge_node(2,ne))
edge_node=0

!Assign global edge values
e=0
do t=1,nt
    do f=1,3
        if (face_edge(f,t)/=0) cycle
        e=e+1
        face_edge(f,t)=e

        a=f+1               !a and b are endpoints of specific face (vertices)
        if (a==4) a=1       ! For example if f=1 then vertices of this edge are a=2 & b=3
        b=a+1         
        if (b==4) b=1                    

        n1=vertex(a,t)      !assigns variable global vertex #
        n2=vertex(b,t)
        if (n1>n2) then     ! the vertices are switched for convention, where 1st is always smaller than 2nd
            temp=n1
            n1=n2
            n2=temp
        endif
        edge_node(1,e)=n1
        edge_node(2,e)=n2

        t2=neighbor(f,t)
        if (t2==0) cycle
        f2=neighbor_face(f,t)
        if (f2<1.or.f2>3) stop 'meshmap: invalid neighbor face'
        if (neighbor(f2,t2)/=t) stop 'meshmap: neighbor mismatch'
        if (neighbor_face(f2,t2)/=f) stop 'meshmap: face mismatch'
        if (face_edge(f2,t2)/=0) stop 'meshmap: duplicate edge'
        face_edge(f2,t2)=e
    enddo
enddo
if (e/=ne) stop 'meshmap: incorrect edge count'

area=0.5d0*Htri*dble(h)
    do t=1,nt
        x1=xnode(vertex(1,t))
        y1=ynode(vertex(1,t))
        x2=xnode(vertex(2,t))
        y2=ynode(vertex(2,t))
        x3=xnode(vertex(3,t))
        y3=ynode(vertex(3,t))

        xc(t)=(x1+x2+x3)/3.d0
        yc(t)=(y1+y2+y3)/3.d0

        do f=1,3
            a=f+1
            if (a==4) a=1
            b=a+1
            if (b==4) b=1
            !Calculate the normals in x & y for directions
            norm_x(f,t)=ynode(vertex(b,t))-ynode(vertex(a,t))
            norm_y(f,t)=xnode(vertex(a,t))-xnode(vertex(b,t))

            ! bc_face = 0: interior face
            ! bc_face = 1: outward normal points left
            ! bc_face = 2: outward normal points right
            ! bc_face = 3: horizontal face, normal points down
            ! bc_face = 4: horizontal face, normal points up

            if (neighbor(f,t)/=0) cycle
            if (iy(a,t)==iy(b,t)) then !if both vertices on same tow, downward triangle

                if (norm_y(f,t)>0.d0) then 

                    bc_face(f,t)=4

                else

                    bc_face(f,t)=3

                endif

            elseif (norm_x(f,t)<0.d0) then

                bc_face(f,t)=1

            else

                bc_face(f,t)=2

            endif
        enddo
    enddo



end subroutine meshmap