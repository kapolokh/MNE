subroutine ddsolve(mu,eta,Sigma_T,q,area,norm_x,norm_y,psi_face_in,psi_vertex_in,psi,psi_face_out,psi_vertex_out)
implicit none
!Inputs
real(8), intent(in) :: mu, eta                      !Directional Cosines 
real(8), intent(in) :: Sigma_T 
real(8), intent(in) :: q
real(8), intent(in) :: area
real(8), intent(in) :: norm_x(3), norm_y(3)
real(8), intent(in) :: psi_face_in(3), psi_vertex_in(3) 
!Ouputs
real(8), intent(out) :: psi,psi_face_out(3), psi_vertex_out(3)
!Locals
integer :: nin,nout,fi(2),fo(2)
real(8) :: D(3)
integer :: f,i,j,k
real(8) :: ai,aj,ak,psi_i,psi_j,v_j,v_k

!Calculate streaming coefficeint for each side 
D=mu*norm_x+eta*norm_y                                  

!Initialize counters: see how many incoming/outgoing faces
nin=0
nout=0
fi=0
fo=0
!Initialize the outgoing fluxes
psi=0.0d0
psi_face_out=0.0d0
psi_vertex_out=0.0d0

!Digitalize which faces are incoming/outgoing based on the sign of streaming coefficient
do f=1,3
    if (D(f)<0) then
        nin=nin+1
        fi(nin)=f               !Stores index of faces which are incoming
    elseif (D(f)>0) then
        nout=nout+1
        fo(nout)=f
    endif
enddo

!Case 1: Two Incoming Faces, One Outgoing Face
if (nin==2 .and. nout==1) then
    i=fi(1)
    j=fi(2)
    k=fo(1)
    ai=abs(D(i))
    aj=abs(D(j))
    ak=abs(D(k))
    psi_i=psi_face_in(i)
    psi_j=psi_face_in(j)

    psi=((ai+ak)*psi_i+(aj+ak)*psi_j+area*q)/(3.0d0*ak+Sigma_T*area)
    psi_face_out(k)=3.0d0*psi-psi_i-psi_j
    psi_vertex_out(i)=3.0d0*psi-2.0d0*psi_i
    psi_vertex_out(j)=3.0d0*psi-2.0d0*psi_j

!Case 2: One Incoming Face, Two Outgoing Faces
elseif(nin==1 .and. nout==2) then
    i=fi(1)
    j=fo(1)
    k=fo(2)
    ai=abs(D(i))
    aj=abs(D(j))
    ak=abs(D(k))
    v_j=psi_vertex_in(j)
    v_k=psi_vertex_in(k)

    psi=((ai+aj)*v_j+(ai+ak)*v_k+2.0d0*area*q)/(3.0d0*aj+3.0d0*ak+2.0d0*Sigma_T*area)
    psi_face_out(j)=(3.0d0*psi-v_j)/2.0d0
    psi_face_out(k)=(3.0d0*psi-v_k)/2.0d0
else
    error stop 'ddsolve: unsupported face in/out configuration'
endif

end subroutine ddsolve 