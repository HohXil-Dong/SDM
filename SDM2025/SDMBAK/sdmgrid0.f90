! Geometry and directional finite-volume curvature for idisc=0 only.
! Coordinates pl,pw and lengths are metres; patches are cell-centred.
subroutine sdmgrid0(ierr)
  use sdmalloc
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, intent(out) :: ierr
  integer :: is, i, j, k, a, b, pass, e, old
  real(8) :: tol, smin, smax, wmin, wmax, area, ds, dw, os, ow
  real(8) :: dl, dd, norm2, factor, det, trace, base, angle, wi, wj
  real(8) :: d(2), tangent(2), inv(2,2), z(2)
  real(8), allocatable :: grad(:,:,:), normal(:,:,:), flux(:)

  ierr=0
  tol=1.d-5  ! 0.01 mm, larger than rounding of generated patch files.
  do is=1,ns
    a=nps1(is); b=nps2(is)
    if (b<a) error stop 'idisc=0: empty segment'
    if (.not.all(ieee_is_finite(plat(a:b))) .or. &
        .not.all(ieee_is_finite(plon(a:b))) .or. &
        .not.all(ieee_is_finite(pl(a:b))) .or. &
        .not.all(ieee_is_finite(pw(a:b))) .or. &
        .not.all(ieee_is_finite(pz(a:b))) .or. &
        .not.all(ieee_is_finite(dlen(a:b))) .or. &
        .not.all(ieee_is_finite(dwid(a:b))) .or. &
        .not.all(ieee_is_finite(strike(a:b))) .or. &
        .not.all(ieee_is_finite(dip(a:b)))) &
        error stop 'idisc=0: non-finite geometry'
    if (any(dlen(a:b)<=tol) .or. any(dwid(a:b)<=tol)) &
        error stop 'idisc=0: patch lengths/widths must be positive'
    if (any(dip(a:b)<=0.d0) .or. any(dip(a:b)>=180.d0)) &
        error stop 'idisc=0: require 0 < dip < 180 degrees'
    base=pz(a)-pw(a)*dsin(dip(a)*DEG2RAD)
    do i=a,b
      angle=modulo(strike(i)-strike(a)+180.d0,360.d0)-180.d0
      if (abs(angle)>1.d-7 .or. abs(dip(i)-dip(a))>1.d-7) &
          error stop 'idisc=0: each segment must be planar (constant strike/dip)'
      if (abs(pz(i)-pw(i)*dsin(dip(i)*DEG2RAD)-base)>tol) &
          error stop 'idisc=0: depth inconsistent with centre pw in metres'
      if (pz(i)-0.5d0*dwid(i)*dsin(dip(i)*DEG2RAD)<-tol) &
          error stop 'idisc=0: patch extends above the free surface'
    enddo
    smin=minval(pl(a:b)-0.5d0*dlen(a:b))
    smax=maxval(pl(a:b)+0.5d0*dlen(a:b))
    wmin=minval(pw(a:b)-0.5d0*dwid(a:b))
    wmax=maxval(pw(a:b)+0.5d0*dwid(a:b))
    area=sum(parea(a:b))
    if (abs(area-(smax-smin)*(wmax-wmin))> &
        tol*2.d0*(smax-smin+wmax-wmin)) &
        error stop 'idisc=0: patches do not tile a complete rectangular segment'
  enddo

  ! Every positive-length shared edge is retained, including one-to-many.
  ! A nearest-centre neighbour is also recorded in the legacy four arrays;
  ! those arrays are NOT used to discard edges from the new operator.
  nedge0=0
  do pass=1,2
    e=0
    do is=1,ns
      do i=nps1(is),nps2(is)
        do j=i+1,nps2(is)
          ds=pl(j)-pl(i); dw=pw(j)-pw(i)
          os=min(pl(i)+dlen(i)/2,pl(j)+dlen(j)/2) &
             -max(pl(i)-dlen(i)/2,pl(j)-dlen(j)/2)
          ow=min(pw(i)+dwid(i)/2,pw(j)+dwid(j)/2) &
             -max(pw(i)-dwid(i)/2,pw(j)-dwid(j)/2)
          if (os>tol .and. ow>tol) error stop 'idisc=0: overlapping patches'
          if (abs(dw)<tol) then
            if (abs(dlen(i)-dlen(j))>tol .or. abs(dwid(i)-dwid(j))>tol) &
                error stop 'idisc=0: patch sizes must be constant within a row'
          endif
          k=0
          if (abs(abs(ds)-(dlen(i)+dlen(j))/2)<tol .and. ow>tol) then
            k=1; dl=ow; dd=abs(ds)
          else if (abs(abs(dw)-(dwid(i)+dwid(j))/2)<tol .and. os>tol) then
            k=2; dl=os; dd=abs(dw)
          endif
          if (k==0) cycle
          e=e+1
          if (pass==2) then
            edge0(:,e)=[i,j]; axis0(e)=k
            length0(e)=dl; normal0(e)=dd
            distance0(e)=sqrt(ds*ds+dw*dw)
          endif
        enddo
      enddo
    enddo
    if (pass==1) then
      nedge0=e
      allocate(edge0(2,e),axis0(e),length0(e),normal0(e),distance0(e),stat=ierr)
      if (ierr/=0) error stop 'sdmgrid0: edge allocation failed'
    endif
  enddo
  ipsl=0; ipsr=0; ipsu=0; ipsd=0
  do e=1,nedge0
    do pass=1,2
      i=edge0(pass,e); j=edge0(3-pass,e)
      if (axis0(e)==1) then
        if (pl(j)<pl(i)) then
          old=ipsl(i)
        else
          old=ipsr(i)
        endif
      else
        if (pw(j)<pw(i)) then
          old=ipsu(i)
        else
          old=ipsd(i)
        endif
      endif
      if (old>0) then
        if ((pl(old)-pl(i))**2+(pw(old)-pw(i))**2<=distance0(e)**2) cycle
      endif
      if (axis0(e)==1) then
        if (pl(j)<pl(i)) then
          ipsl(i)=j
        else
          ipsr(i)=j
        endif
      else
        if (pw(j)<pw(i)) then
          ipsu(i)=j
        else
          ipsd(i)=j
        endif
      endif
    enddo
  enddo

  allocate(grad(2,nps,nps),normal(2,2,nps),flux(nps), &
           lap(nps,nps,2),stat=ierr)
  if (ierr/=0) error stop 'sdmgrid0: operator allocation failed'
  grad=0.d0; normal=0.d0; lap=0.d0
  ! Inverse-distance-squared least-squares gradients at patch centres.
  do e=1,nedge0
    do pass=1,2
      i=edge0(pass,e); j=edge0(3-pass,e)
      d=[pl(j)-pl(i),pw(j)-pw(i)]
      norm2=sum(d*d)
      do k=1,2
        normal(k,:,i)=normal(k,:,i)+d(k)*d/norm2
      enddo
      grad(:,j,i)=grad(:,j,i)+d/norm2
      grad(:,i,i)=grad(:,i,i)-d/norm2
    enddo
  enddo
  do i=1,nps
    trace=normal(1,1,i)+normal(2,2,i)
    if (trace==0.d0) cycle  ! Single isolated patch: no spatial roughness.
    det=normal(1,1,i)*normal(2,2,i)-normal(1,2,i)**2
    if (det>1.d-12*trace**2) then
      inv(1,1)=normal(2,2,i)/det; inv(2,2)=normal(1,1,i)/det
      inv(1,2)=-normal(1,2,i)/det; inv(2,1)=inv(1,2)
    else
      ! Exact rank-one pseudoinverse for a single row/column of centres.
      inv=normal(:,:,i)/trace**2
    endif
    do j=1,nps
      z=matmul(inv,grad(:,j,i))
      grad(:,j,i)=z
    enddo
  enddo
  do e=1,nedge0
    i=edge0(1,e); j=edge0(2,e); k=axis0(e)
    tangent=[pl(j)-pl(i),pw(j)-pw(i)]
    tangent(k)=0.d0
    ! Interpolate gradients to the face using normal centre-to-face distances.
    if (k==1) then
      wi=dlen(j)/(dlen(i)+dlen(j))
    else
      wi=dwid(j)/(dwid(i)+dwid(j))
    endif
    wj=1.d0-wi
    ! Normal derivative = (u_j-u_i - face_gradient.tangent)/normal distance.
    ! The correction is essential where centres across a T junction are skew.
    flux=-(tangent(1)*(wi*grad(1,:,i)+wj*grad(1,:,j)) &
          +tangent(2)*(wi*grad(2,:,i)+wj*grad(2,:,j)))
    flux(j)=flux(j)+1.d0; flux(i)=flux(i)-1.d0
    factor=length0(e)/normal0(e)
    lap(i,:,k)=lap(i,:,k)+factor*flux/parea(i)
    lap(j,:,k)=lap(j,:,k)-factor*flux/parea(j)
  enddo
  ! Missing exterior faces carry zero normal derivative (no zero-slip padding).
  ! Each internal flux enters its two cells with opposite signs.
  deallocate(grad,normal,flux)
  write(*,'(a,i8,a)') ' idisc=0: ',nedge0,' shared-edge connections'
end subroutine sdmgrid0

