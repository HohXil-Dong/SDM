      subroutine sdmzhy(ierr)
      use sdmalloc
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer*4 ierr,ips,iobs
      real*8 zhysum
c
c     Shared Zhang-inspired slip weights, independent of geometry input.
c     q_i = RMS(two-component raw G block)/area_i; z_i = q_i/RMS_A(q).
c     Area normalization removes the trivial area contribution from q,
c     NOT from G. x_i=z_i*u_i; both slip components use the same z_i.
c     Block norms and area-weighted RMS extend Zhang (2025), Eq. (12).
c
      allocate(zhy(nps),stat=ierr)
      if(ierr.ne.0)error stop 'sdmzhy: allocation failed'
      zhy=1.d0
      if(ismooth.eq.2)then
        if(izhy.eq.1)write(*,'(a)')
     &    ' ismooth=2: izhy ignored for stress smoothing; zhy=1'
        return
      endif
      if(izhy.ne.1)return
      if(nobs.le.0.or.any(parea.le.0.d0))
     &  error stop 'sdmzhy: observations and positive areas required'
      do ips=1,nps
        zhy(ips)=0.d0
        do iobs=1,nobs
          zhy(ips)=zhy(ips)
     &      +datgrn(1,ips,iobs)**2+datgrn(2,ips,iobs)**2
        enddo
        zhy(ips)=dsqrt(zhy(ips)/dble(nobs))/parea(ips)
      enddo
      if(any(zhy.le.0.d0).or..not.all(ieee_is_finite(zhy)))
     &  error stop 'sdmzhy: zero or non-finite patch sensitivity'
      zhysum=dsqrt(sum(parea*zhy**2)/sum(parea))
      if(zhysum.le.0.d0.or..not.ieee_is_finite(zhysum))
     &  error stop 'sdmzhy: invalid sensitivity normalization'
      zhy=zhy/zhysum
      return
      end
