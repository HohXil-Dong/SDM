! Structured curved-grid topology and legacy local-rectangle approximation.
! Node construction and equivalent rectangle geometry stay in sdmdisc.
subroutine sdmgrid1(ierr)
  use sdmalloc
  implicit none
  integer, intent(out) :: ierr
  integer :: is, il, iw, i, j, k, side, neighbours(4)
  real(8) :: coefficient(2)

  allocate(lap(nps,nps,2),stat=ierr)
  if (ierr/=0) error stop 'sdmgrid1: operator allocation failed'
  lap=0.d0
  ipsl=0; ipsr=0; ipsu=0; ipsd=0
  do is=1,ns
    do il=1,nlength(is)
      do iw=1,nwidth(is)
        ! sdmdisc ordering: along strike outside, down dip inside.
        i=nps1(is)+(il-1)*nwidth(is)+iw-1
        if (il>1) ipsl(i)=i-nwidth(is)
        if (il<nlength(is)) ipsr(i)=i+nwidth(is)
        if (iw>1) ipsu(i)=i-1
        if (iw<nwidth(is)) ipsd(i)=i+1
        neighbours=[ipsl(i),ipsr(i),ipsu(i),ipsd(i)]
        coefficient=[1.d0/dlen(i)**2,1.d0/dwid(i)**2]
        do side=1,4
          j=neighbours(side)
          if (j==0) cycle  ! Exterior zero flux; no artificial self-damping.
          k=(side+1)/2
          lap(i,j,k)=lap(i,j,k)+coefficient(k)
          lap(i,i,k)=lap(i,i,k)-coefficient(k)
        enddo
      enddo
    enddo
  enddo
end subroutine sdmgrid1
