subroutine sweep(I,J,K,K_tot,M,nt,BCL,BCR,BCH,cell_id,updown,cell_mat,mu,eta,w,Sigma_T,q,area,norm_x,norm_y, & 
                    neighbor,neighbor_face,bc_face,phi,psi_face_out,psi_vertex_out)
implicit none
!Inputs
integer, intent(in) :: I,J,K,K_tot,M,nt
integer, intent(in) :: BCL,BCR,BCH
integer, intent(in) :: cell_id(I,J),updown(nt),cell_mat(nt)
real(8), intent(in) :: mu(K_tot),eta(K_tot),w(K_tot)
real(8), intent(in) :: Sigma_T(M),q(nt)
real(8), intent(in) :: area(nt),norm_x(3,nt),norm_y(3,nt)
integer, intent(in) :: neighbor(3,nt),neighbor_face(3,nt)
integer, intent(in) :: bc_face(3,nt)
!Outputs
real(8), intent(out) :: phi(nt)
real(8), intent(inout) :: psi_face_out(3,nt,K_tot),psi_vertex_out(3,nt,K_tot)
!Locals
integer :: ii,jj,s,n,l,diag
integer :: j_start,j_step,j_end,d_start,d_step,d_end,pass,npass
integer :: t,t2,f,f2,v,nr,nin,bc,s_ref(3),lref
real(8) :: D(3),psi,psi_face_in(3),psi_vertex_in(3)
logical :: occupied

phi=0.0d0

do s=1,6
    npass = 1
    !Introduce all possible starting positions for each sectant sweep
    !In sectant 2 and 5 we do subsweeps, hence npass=2
    select case(s)
    case(1)
        d_start=1-I
        d_step=1
        d_end=J-1
        s_ref=(/4,2,6/)
    case(2)
        d_start=I
        d_step=-1
        d_end=1
        npass=2
        s_ref=(/3,1,5/)
    case(3)
        d_start=I+J
        d_step=-1
        d_end=2
        s_ref=(/2,6,4/)
    case(4)
        d_start=J-1
        d_step=-1
        d_end=1-I
        s_ref=(/1,5,3/)
    case(5)
        d_start=1
        d_step=1
        d_end=I
        npass=2
        s_ref=(/6,4,2/)
    case(6)
        d_start=2
        d_step=1
        d_end=I+J
        s_ref=(/5,3,1/)
    end select

    do l=1,K
        !Calculate n to obtain specific angle we need, indexing into mu(n)
        n=(s-1)*K+l     
        !Here we define lref - reflected sibling of l
        if (BCL==1 .or. BCR==1 .or. BCH==1) then
            do lref=1,K
                if (abs(mu(l)-mu(5*K+lref))<1.0d-10 .and. abs(eta(l)+eta(5*K+lref))<1.0d-10) exit 
            enddo
            if (lref>K) error stop "sweep: reflected ordinate not found"
        endif

        !Start the sweep
        !Define starting position
        j_start=1
        j_end=J
        j_step=1

        do diag=d_start,d_end,d_step
            do pass=1,npass
                occupied=.false.
                do jj=j_start,j_end,j_step
                    select case(s)
                    case(1,4)
                        ii=jj-diag
                    case(3,6)
                        ii=diag-jj
                    case(2,5)
                        ii=diag
                    end select
                    if (ii<1 .or. ii>I) cycle
                    t=cell_id(ii,jj)
                    if (t==0) cycle
                    if (s==2 .and. updown(t) /= pass) cycle
                    if (s==5 .and. updown(t) /= 3-pass) cycle
                    occupied = .true.
                    D=mu(n)*norm_x(:,t)+eta(n)*norm_y(:,t)
                    !Count how many incoming faces are to decide which case to use
                    nin=count(D<0.0d0) 

                    psi_face_in=0.0d0 
                    psi_vertex_in=0.0d0

                    do f=1,3
                        if (D(f)>=0.0d0) cycle
                        t2=neighbor(f,t)
                        if (t2>0) then
                            f2=neighbor_face(f,t)
                            nr=n
                        else
                            select case(bc_face(f,t))
                            case(1)
                                bc=BCL
                            case(2)
                                bc=BCR
                            case(3,4)
                                bc=BCH
                            case default
                                error stop "sweep: invalid boundary face"
                            end select

                            if (bc==0) cycle
                            t2=t
                            f2=f
                            nr=(s_ref(f)-1)*K+lref     !Calculates into what global ordiante the neutron is reflected
                        endif

                        if (nin==2) then               !Check if Case 1
                            psi_face_in(f)=psi_face_out(f2,t2,nr)   !Assign the outgoing flux of t1 as incoming flux of t2
                        else
                            do v=1,3
                                if (v==f) cycle
                                if (t2==t) then
                                    psi_vertex_in(v)=psi_vertex_out(v,t2,nr)       !Refelctive boundary
                                else
                                    psi_vertex_in(v)=psi_vertex_out(6-f-v,t2,nr)   !next triangle
                                endif
                            enddo
                        endif
                    enddo

                    call ddsolve(mu(n),eta(n),Sigma_T(cell_mat(t)),q(t),area(t),norm_x(:,t),norm_y(:,t), &
                                    psi_face_in,psi_vertex_in,psi,psi_face_out(:,t,n),psi_vertex_out(:,t,n))
                                    
                    phi(t)=phi(t)+w(n)*psi
                enddo

                if (.not. occupied) cycle
                if (j_step==-1) then
                    j_start=1
                    j_end=J
                    j_step=1
                else
                    j_start=J
                    j_end=1
                    j_step=-1
                endif
            enddo
        enddo
    enddo
enddo
      



end subroutine sweep