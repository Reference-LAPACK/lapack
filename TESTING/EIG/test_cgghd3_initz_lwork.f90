! Check CGGHD3 with matrices Q and Z supplied by the caller, with the optimal
! and with shorter workspace:
! - the transformations must be applied to all rows of Z for COMPZ = 'V',
!   also for COMPQ = 'I';
! - nothing may be written behind WORK(LWORK) for any LWORK >= 1.
program test_cgghd3_initz_lwork
  use, intrinsic :: iso_fortran_env, only: sp => real32
  implicit none
  ! Orders above the default block size of 32, so that the reference
  ! implementation uses blocked code if the workspace is long enough.
  integer, parameter :: nval(3) = [ 64, 96, 160 ]
  integer :: i, nfail, nrun
  external :: set_lapack_xerbla, xerbla_fail

  ! The default XERBLA stops without an error code.
  call set_lapack_xerbla(xerbla_fail)

  nfail=0; nrun=0
  do i=1,size(nval)
    call check(nval(i),1,nval(i))
    call check(nval(i),4,nval(i)-5)
  end do
  print '(a,i0,a,i0,a)', 'CGGHD3: ',nfail,' of ',nrun,' calls failed'
  if(nfail/=0) stop 1

contains

  subroutine check(n,ilo,ihi)
    integer, intent(in) :: n, ilo, ihi
    character, parameter :: compq(4) = [ 'I', 'I', 'V', 'V' ]
    character, parameter :: compz(4) = [ 'I', 'V', 'I', 'V' ]
    complex(sp), parameter :: guard = -12345
    complex(sp), allocatable :: a(:,:), b(:,:), h(:,:), t(:,:), q(:,:), z(:,:)
    complex(sp), allocatable :: work(:)
    complex(sp) :: query(1)
    real(sp) :: resid(4), tol
    real(sp), external :: slamch
    integer :: iseed(4), lwval(5), i, j, info, job, lw, lwkopt, lwork
    logical :: overrun, finite
    external :: cgghd3, clarnv

    allocate(a(n,n),b(n,n),h(n,n),t(n,n),q(n,n),z(n,n))
    tol=10*real(n,sp)*slamch('Precision')

    ! A is upper triangular outside of rows and columns ILO to IHI.
    iseed=[ 1, 2, 3, 5 ]
    do j=1,n
      call clarnv(2,iseed,n,a(1,j))
      call clarnv(2,iseed,n,b(1,j))
      b(j+1:n,j)=0
      if(j<ilo .or. j>ihi) then
        a(j+1:n,j)=0
      else
        a(max(j,ihi)+1:n,j)=0
      end if
    end do

    call cgghd3('I','I',n,ilo,ihi,h,n,t,n,q,n,z,n,query,-1,info)
    if(info/=0) then
      print '(a,i0)', 'Workspace query: INFO=',info
      stop 1
    end if
    lwkopt=int(real(query(1)))
    if(lwkopt<1) then
      print '(a,i0)', 'Workspace query: optimal LWORK=',lwkopt
      stop 1
    end if
    lwval=[ 1, 12*n, max(1,lwkopt/2), max(1,lwkopt-1), lwkopt ]
    ! Leave enough room to detect an overrun without a crash.
    allocate(work(max(lwkopt,12*n)+6*n*64))

    do lw=1,size(lwval)
      lwork=lwval(lw)
      do job=1,size(compq)
        h=a; t=b
        ! The matrix supplied for 'V' reverses the order of the rows.  Its
        ! contents must be ignored for 'I'.
        q=0
        do i=1,n
          q(i,n+1-i)=1
        end do
        z=q
        work=guard
        call cgghd3(compq(job),compz(job),n,ilo,ihi,h,n,t,n,q,n,z,n, &
                    work,lwork,info)
        overrun=any(work(lwork+1:)/=guard)
        if(compq(job)=='V') q=q(n:1:-1,:)
        if(compz(job)=='V') z=z(n:1:-1,:)
        resid(1)=residual(a,h,q,z)
        resid(2)=residual(b,t,q,z)
        resid(3)=orthogonality(q)
        resid(4)=orthogonality(z)
        ! MAXVAL may ignore a NaN, so look for it in the matrices.
        finite=all_finite(h) .and. all_finite(t) .and. all_finite(q) &
          .and. all_finite(z)
        nrun=nrun+1
        if(info/=0 .or. overrun .or. .not.finite .or. &
            .not.all(resid<=tol) .or. &
            below(h,1) .or. below(t,0)) then
          nfail=nfail+1
          print '(4a,4(a,i0),2(a,l1),a,4es10.2)', &
            'COMPQ=',compq(job),' COMPZ=',compz(job), &
            ' N=',n,' ILO=',ilo,' LWORK=',lwork,' INFO=',info, &
            ' overrun=',overrun,' finite=',finite, &
            ' residuals A, B, Q, Z:',resid
        end if
      end do
    end do
  end subroutine

  ! False for an infinite entry or a NaN.
  function all_finite(h) result(l)
    complex(sp), intent(in) :: h(:,:)
    logical :: l
    l=all(abs(h)<=huge(1.0_sp))
  end function

  ! Largest entry of A - Q*H*Z**H relative to that of A.
  function residual(a,h,q,z) result(r)
    complex(sp), intent(in) :: a(:,:), h(:,:), q(:,:), z(:,:)
    real(sp) :: r
    r=maxval(abs(a-matmul(q,matmul(h,conjg(transpose(z))))))
    r=r/maxval(abs(a))
  end function

  ! Largest entry of I - Q*Q**H.
  function orthogonality(q) result(r)
    complex(sp), intent(in) :: q(:,:)
    complex(sp), allocatable :: e(:,:)
    real(sp) :: r
    integer :: i
    e=matmul(q,conjg(transpose(q)))
    do i=1,size(q,1)
      e(i,i)=e(i,i)-1
    end do
    r=maxval(abs(e))
  end function

  ! Is there a nonzero entry below the K-th subdiagonal?
  function below(h,k) result(l)
    complex(sp), intent(in) :: h(:,:)
    integer, intent(in) :: k
    logical :: l
    integer :: j
    l=.false.
    do j=1,size(h,2)
      l=l .or. any(h(j+k+1:,j)/=0)
    end do
  end function

end program

subroutine xerbla_fail(srname,info)
  implicit none
  character(len=*), intent(in) :: srname
  integer, intent(in) :: info
  print '(3a,i0)', 'XERBLA was called by ',trim(srname),', INFO = ',info
  stop 1
end subroutine
