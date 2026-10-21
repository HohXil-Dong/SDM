! Common assembly: rows=(patch, component, direction), columns=(patch, component).
! L acts on physical slip or stress; correction columns remain zero.
subroutine sdmsmooth(ierr)
  use sdmalloc
  implicit none
  integer, intent(out) :: ierr
  integer :: i,j,k,a,b,m,n
  real(8) :: factor
  real(8), allocatable :: response(:)
  ierr=0
  smogrnmat=0.d0
  if (ismooth==1) then
    do i=1,nps
      factor=sqrt(parea(i))*zhy(i)
      do k=1,2
        do a=1,2
          m=4*(i-1)+2*(a-1)+k
          do j=1,nps
            n=2*(j-1)+a
            smogrnmat(m,n)=factor*lap(i,j,k)/zhy(j)
          enddo
        enddo
      enddo
    enddo
  else
    allocate(response(nps))
    do j=1,nps
      do a=1,2
        n=2*(j-1)+a
        do b=1,2
          do k=1,2
            response=matmul(lap(:,:,k),strgrn(a,j,b,:))
            do i=1,nps
              m=4*(i-1)+2*(b-1)+k
              smogrnmat(m,n)=sqrt(parea(i))*response(i)/zhy(j)
            enddo
          enddo
        enddo
      enddo
    enddo
    deallocate(response)
  endif
  ! No column renormalization: it would destroy the physical area/distance
  ! weights and the constant-slip nullspace. Correction columns stay zero.
end subroutine sdmsmooth
