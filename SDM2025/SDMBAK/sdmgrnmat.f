      subroutine sdmgrnmat(ierr)
      use sdmalloc
      implicit none
      integer*4 ierr
c
c     Green's functions matrix element Mnm
c
c     Last modified: Zhuhai, Dec 7, 2025, by R. Wang
c
      integer*4 m,n,ira,ips,iobs,ipar
      real*8 paru,wfsum
c
c     observation matrix
c     m(1:nobs): row, n(1:2*nps+ndpar): column
c
      paru=0.d0
      wfsum=0.d0
      do iobs=1,nobs
        m=iobs
        n=0
        do ips=1,nps
          do ira=1,2
            n=n+1
            obsgrnmat(m,n)=wf(iobs)*datgrn(ira,ips,iobs)/zhy(ips)
            paru=paru+obsgrnmat(m,n)**2
            wfsum=wfsum+wf(iobs)**2
          enddo
        enddo
      enddo
c
c     offunit: a very important parameter to avoid loss-of-precision problem!
c
      paru=dsqrt(paru/wfsum)
      do ipar=1,ndpar
        dparunit(ipar)=paru/dparunit(ipar)
      enddo
c
      do iobs=1,nobs
        m=iobs
        do ipar=1,ndpar
          n=nps*2+ipar
          obsgrnmat(m,n)=wf(iobs)*corrgrn(ipar,iobs)*dparunit(ipar)
        enddo
      enddo
c
c     Geometry-independent physical smoothing, including zero nuisance columns.
c
      call sdmsmooth(ierr)
      return
      end
