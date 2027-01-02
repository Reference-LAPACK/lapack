! Check eigenvectors of upper triangular matrices from ZTREVC, ZTREVC3 and
! ZGEEV, above all left ones.  For each left vector ZTREVC and ZTREVC3 solve
! with a trailing block of T.  The solver ZLATRS needs the norms of the
! columns of this block.
program test_ztrevc_left
  use, intrinsic :: iso_fortran_env, only: wp => real64
  implicit none
  integer, parameter :: nmax=12
  complex(wp) :: a(nmax,nmax)
  logical :: odd(nmax)
  integer :: i, j, nfail
  external :: ztrevc, ztrevc3, zgeev

  nfail=0
  odd=[ (mod(j,2)==1, j=1,nmax) ]

  ! ZLATRS must scale the solution before the last dot product.
  a=0; a(1,2)=1; a(2,3)=1.0e20_wp
  call run('scaled solve',3,odd)

  ! ZLATRS must not call ZTRSV.
  a=0; a(1,2)=1
  do j=2,5
    a(j,j)=1
    if(j>2) a(j-1,j)=1.0e120_wp
  end do
  call run('no ZTRSV',5,odd)

  ! Ordinary matrix with distinct eigenvalues that are not real.
  do j=1,nmax
    do i=1,nmax
      a(i,j)=cmplx(cos(real(i+2*j,wp)),sin(real(3*i-j,wp)),wp)
      if(i>j) a(i,j)=0
    end do
    a(j,j)=cmplx(j,3-2*j,wp)
  end do
  call run('complex',nmax,odd)

  ! Column 3 has a large entry outside of the trailing block for vector 2.
  ! If ZLATRS used its full norm, the last entry of the vector would underflow.
  a=0
  do j=1,5
    a(:j-1,j)=1; a(j,j)=merge(1.0e300_wp,1.0_wp,j>3)*real(j,wp)
  end do
  a(1,3)=1.0e300_wp; a(2,4)=1.0e300_wp; a(2,5)=1.0e150_wp
  call run('large norm',5,[ .false., .true., .true., .false., .false. ])

  ! The norms of columns 4 and 5 overflow, but not in the trailing blocks for
  ! vectors 2 to 4, where all entries outside of the diagonal are small.
  a=0
  do j=1,5
    a(:j-1,j)=1.0e-20_wp; a(j,j)=real(j,wp)
  end do
  a(1:2,4:5)=0.6_wp*huge(1.0_wp)
  call run('infinite norm',5,[ .false., .true., .true., .true., .false. ])

  if(nfail/=0) stop 1

contains

  ! Compute only the left vectors, then both sides, for each HOWMNY.
  subroutine run(name,n,select)
    character(*), intent(in) :: name
    integer, intent(in) :: n
    logical, intent(in) :: select(:)
    integer, parameter :: nb=8
    character, parameter :: howmny(0:2) = [ 'S', 'A', 'B' ]
    complex(wp) :: t(n,n), q(n,n), vl(n,n), vr(n,n), w(n)
    complex(wp), allocatable :: work(:)
    real(wp), allocatable :: rwork(:)
    integer, allocatable :: k(:)
    logical :: free(n), ok
    character :: h, side
    character(:), allocatable :: label
    integer :: i, info, j, l, lwork, m

    do i=0,5
      side=merge('L','B',i<3); h=howmny(mod(i,3))
      k=pack([ (l, l=1,n) ],select(:n) .or. h/='S')
      ! For 'B' Q reverses the order of the rows.
      q=0
      do l=1,n
        if(h=='B') q(l,n+1-l)=1
      end do
      ! ZTREVC, then ZTREVC3 without and with blocked back-transformation.
      ! The arrays have the documented size, so that valgrind sees an overrun.
      do j=1,3
        lwork=merge(n+2*n*nb,2*n,j==3)
        allocate(work(lwork),rwork(n))
        t=a(:n,:n); vl=q; vr=q
        if(j==1) then
          call ztrevc(side,h,select,n,t,n,vl,n,vr,n,n,m,work,rwork,info)
        else
          call ztrevc3(side,h,select,n,t,n,vl,n,vr,n,n,m,work,lwork,rwork,n,info)
        end if
        deallocate(work,rwork)
        if(h=='B') then
          vl=vl(n:1:-1,:); vr=vr(n:1:-1,:)
        end if
        label=name//merge(', ZTREVC  ',', ZTREVC3 ',j==1)//side//h
        if(info/=0 .or. m/=size(k) .or. any(t/=a(:n,:n))) then
          call report(.false.,'INFO, M or T',label)
          cycle
        end if
        ! Only the first M columns are defined.
        call report(good(t,k,vl(:,:m)),'left vectors',label)
        ! Right vectors of T are left ones of T**H.  Reverse the order of the
        ! rows and columns to make it upper triangular.
        if(side=='B') call report(good(conjg(transpose(t(n:1:-1,n:1:-1))), &
          n+1-k,vr(n:1:-1,:m)),'right vectors',label)
      end do

      if(h/='A') cycle
      allocate(work(2*n),rwork(2*n))
      t=a(:n,:n)
      call zgeev('V',merge('V','N',side=='B'),n,t,n,w,vl,n,vr,n,work,2*n,rwork,info)
      deallocate(work,rwork)
      ! The order of the eigenvalues is not specified.
      ok=info==0; free=.true.
      do l=1,merge(n,0,ok)
        j=minloc(abs(w(l)-[ (a(m,m), m=1,n) ]),1,free)
        ok=ok .and. abs(w(l)-a(j,j))<=real(n,wp)*epsilon(1.0_wp)*abs(a(j,j))
        free(j)=.false.
      end do
      label=name//', ZGEEV '//side
      call report(ok,'INFO or eigenvalues',label)
      call report(good(a(:n,:n),k,vl,w),'left vectors',label)
      if(side=='B') call report(good(conjg(transpose(a(:n,:n))),k,vr,conjg(w)), &
        'right vectors',label)
    end do
  end subroutine

  ! Is V(:,L) the left vector of the upper triangular matrix B for the
  ! eigenvalue B(K(L),K(L)), or for W(L) with the normalization of ZGEEV?
  function good(b,k,v,w) result(ok)
    complex(wp), intent(in) :: b(:,:), v(:,:)
    integer, intent(in) :: k(:)
    complex(wp), intent(in), optional :: w(:)
    complex(wp) :: lambda
    real(wp) :: eps, limit, rn, u(size(v,1))
    integer :: first, j, l
    logical :: ok

    rn=real(size(v,1),wp); eps=rn*epsilon(eps)
    ok=.true.
    do l=1,size(v,2)
      u=abs(real(v(:,l)))+abs(aimag(v(:,l)))
      if(present(w)) then
        lambda=w(l); first=1
        ok=ok .and. abs(norm2(abs(v(:,l)))-1)<=10*eps
      else
        lambda=b(k(l),k(l)); first=k(l)
        ok=ok .and. abs(maxval(u)-1)<=10*eps .and. all(u(:first-1)==0)
      end if
      ! Each component of v**H*B - lambda*v**H must be small, which also
      ! excludes NaN.  The term with U(J)*TINY allows for the lower bound for
      ! differences of eigenvalues.
      do j=1,size(u)
        limit=10*(eps*(sum(u*abs(b(:,j)))+abs(lambda)*u(j)) &
          +rn*(u(j)*tiny(eps)/epsilon(eps)+sum(tiny(eps)*abs(b(first:,j)))))
        ok=ok .and. abs(sum(conjg(v(:,l))*b(:,j))-lambda*conjg(v(j,l)))<=limit
      end do
    end do
  end function

  subroutine report(ok,what,label)
    logical, intent(in) :: ok
    character(*), intent(in) :: what, label
    if(ok) return
    nfail=nfail+1
    print '(4a)', 'Wrong ',what,': ',label
  end subroutine
end program
