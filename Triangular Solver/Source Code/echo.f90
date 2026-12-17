subroutine echo()
    implicit none
    integer :: ii,jj,gg,mm,s,n,Jinput
    real(8) :: pi,gamma,xi
    character(len=99) :: line

    line = repeat('-',99)
    Jinput = J-I+1

    write(out,'(/,a)') 'GEOMETRY AND MATERIALS'
    write(out,'(a)') line
    write(out,'(a,i0,a,i0)') 'ncell   (input rows x columns)    ',I,' x ',Jinput
    write(out,'(a,i0,a,i0)') 'Padded map (I x J)                ',I,' x ',J
    write(out,'(a,es15.8)')  'h       (triangle side length)   ',h
    write(out,'(a,es15.8)')  'div                              ',div
    write(out,'(a,i0)')      'ngroup  (G)                       ',G
    write(out,'(a,i0)')      'nmat    (M)                       ',M
    write(out,'(a,i0)')      'Active triangles (nt)             ',nt
    write(out,'(a,i0)')      'Vertices (nv)                     ',nv
    write(out,'(a,i0)')      'Edges (ne)                        ',ne

    write(out,'(/,a)') 'BOUNDARY CONDITIONS AND ITERATION CONTROLS'
    write(out,'(a)') line
    write(out,'(a,i0,a,i0,a,i0)') 'bc       Left (BCL) = ',BCL,'    Right (BCR) = ',BCR,'    Horizontal (BCH) = ',BCH
    write(out,'(/,a10,2a18)') 'Iteration','tol','maxiter'
    write(out,'(a10,es18.8,i18)') 'Outer',tolo,maxouter
    write(out,'(a10,es18.8,i18)') 'Inner',toli,maxinner

    write(out,'(/,a)') 'CROSS SECTIONS AND FIXED SOURCE'
    write(out,'(a)') line
    write(out,'(2a8,5a16)') 'Group','Mat.','sigt','siga','nusigf','sig1_2','source'
    do gg=1,G
        do mm=1,M
            write(out,'(2i8,5es16.8)') gg,mm,SigmaT(mm,gg),SigmaA(mm,gg),nuSigmaF(mm,gg),Sigma1_2(mm,gg),source(mm,gg)
        enddo
    enddo

    ! Use the same column shift as read_input to recover the original rows.
    write(out,'(/,a)') 'MATERIAL MAP AS ENTERED  (matmap, top row first)'
    write(out,'(a)') line
    do ii=1,I
        write(out,'(*(1x,i0))') (material(ii,jj+I-ii),jj=1,Jinput)
    enddo

    write(out,'(/,a)') 'PADDED MATERIAL MAP USED BY MESHMAP  (0 = inactive)'
    write(out,'(a)') line
    do ii=1,I
        write(out,'(*(1x,i0))') (material(ii,jj),jj=1,J)
    enddo

    write(out,'(/,a)') 'DIRECTIONAL COSINES AND QUADRATURE WEIGHTS'
    write(out,'(a)') line
    write(out,'(a)') 's = sextant, n = global direction. Gamma is measured from the positive x-axis.'
    write(out,'(a)') 'Gamma and |xi| are derived from mu and eta.'
    write(out,'(/,2a5,a13,4a19)') 's','n','Gamma (deg)','mu(n)','eta(n)','|xi(n)|','w(n)'

    pi = acos(-1.0d0)
    do s=1,6
        do n=(s-1)*K+1,s*K
            gamma = atan2(eta(n),mu(n))*180.0d0/pi
            if (gamma < 0.0d0) gamma = gamma+360.0d0
            xi = sqrt(1.0d0-mu(n)**2-eta(n)**2)
            write(out,'(2i5,f13.6,4es19.11)') s,n,gamma,mu(n),eta(n),xi,w(n)
        enddo
    enddo
end subroutine echo
