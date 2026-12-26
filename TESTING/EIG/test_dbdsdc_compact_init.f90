! Check compact-vector output for split 1-by-1 subproblems.
! Q is an output array and must not depend on its incoming contents.
program test_dbdsdc_compact_init
    use, intrinsic :: ieee_arithmetic
    implicit none
    integer, parameter :: rk=kind(1.0d0)
    integer :: failures
    integer, external :: ilaenv
    external :: dbdsdc
    integer :: n, smlsiz, info, i, trial, orient, qstart
    integer, allocatable :: iq(:), iwork(:)
    real(rk), allocatable :: d(:), e(:), q(:), work(:), original(:)
    real(rk) :: u(1,1), vt(1,1), a, b
    character :: uplo
    logical :: ok
    smlsiz=ilaenv(9,'DBDSDC',' ',0,0,0,0)
    n=smlsiz+1
    allocate(d(n), e(n-1), q(n*(2*smlsiz+40)), work(6*n), &
             iq(n*32), iwork(8*n), original(n))
    do i=1,n
      original(i)=(-1.0_rk)**i
    end do
    failures=0
    do orient=1,2
      if (orient==1) then
        uplo='U'; qstart=3
      else
        uplo='L'; qstart=5
      end if
      do trial=1,2
        d=original; e=0; iq=0
        if (trial==1) then
          q=0
        else
          q=ieee_value(0.0_rk,ieee_quiet_nan)
        end if
        call dbdsdc(uplo,'P',n,d,e,u,1,vt,1,q,iq,work,iwork,info)
        ok=info==0 .and. all(d==1.0_rk)
        do i=1,n
          a=q(i+(qstart-1)*n)
          b=q(i+(smlsiz+qstart-1)*n)
          if (.not.ieee_is_finite(a) .or. .not.ieee_is_finite(b)) then
            ok=.false.
          else
            ok=ok .and. abs(a)==1.0_rk .and. abs(b)==1.0_rk &
                  .and. a*b==original(i)
          end if
        end do
        print '(A,1X,A,1X,I0,1X,A,1X,I0,1X,L1)', 'DBDSDC',uplo,trial,'INFO',info,ok
        if (.not.ok) failures=failures+1
      end do
    end do
    deallocate(d, e, q, work, iq, iwork, original)
    call check_lasda(failures)
    if (failures /= 0) stop 1
contains
    subroutine check_lasda(failures)
        integer, intent(inout) :: failures
        external :: dlasda
        integer, parameter :: sm=5, ld=8
        integer :: n,m,sqre,trial,info,i,j,k0,icompq
        integer :: kk(ld),givptr(ld),givcol(ld,2),perm(ld,2),iw(7*ld)
        real(rk) :: d(ld),e(ld),u(ld,sm),vt(ld,sm+1),difl(ld,2), &
            difr(ld,4),z(ld,2),poles(ld,4),givnum(ld,4),c(ld),sn(ld), &
            work(200),a(ld,ld),rec(ld,ld),err,ortho,ref, tol
        logical :: ok
        tol=100*epsilon(1.0_rk)
        do n=1,sm,2
          do sqre=0,1
            m=n+sqre
            do trial=1,3
              a=0; d=0; e=0
              do i=1,n
                d(i)=(-1.0_rk)**i*(0.5_rk+real(i,rk))
                a(i,i)=d(i)
                if(i<m) then
                  e(i)=0.25_rk*real(i,rk)
                  a(i,i+1)=e(i)
                end if
              end do
              if(trial==2) then
                u=ieee_value(0.0_rk,ieee_quiet_nan)
                vt=ieee_value(0.0_rk,ieee_quiet_nan)
              else
                u=0; vt=0
              end if
              icompq=1
              if(trial==3) icompq=0
              call dlasda(icompq,sm,n,sqre,d,e,u,ld,vt,kk,difl,difr,z, &
                          poles,givptr,givcol,ld,perm,givnum,c,sn,work,iw,info)
              ok=info==0 .and. all(d(1:n)>=0)
              if(icompq==0) then
                ok=ok .and. all(u==0) .and. all(vt==0)
              else
                ok=ok .and. all(ieee_is_finite(u(1:n,1:n))) &
                      .and. all(ieee_is_finite(vt(1:m,1:m)))
                if(ok) then
                  rec=0; ortho=0
                  do i=1,n
                    do j=1,m
                      do k0=1,n
                        rec(i,j)=rec(i,j)+u(i,k0)*d(k0)*vt(k0,j)
                      end do
                    end do
                  end do
                  err=maxval(abs(rec(1:n,1:m)-a(1:n,1:m)))/maxval(abs(a))
                  do i=1,n
                    do j=1,n
                      ref=0; if(i==j) ref=1
                      ortho=max(ortho,abs(dot_product(u(1:n,i),u(1:n,j))-ref))
                    end do
                  end do
                  do i=1,m
                    do j=1,m
                      ref=0; if(i==j) ref=1
                      ortho=max(ortho,abs(dot_product(vt(i,1:m),vt(j,1:m))-ref))
                    end do
                  end do
                  ok=err<=tol .and. ortho<=tol
                end if
              end if
              print '(A,3(1X,I0),1X,A,1X,I0,1X,L1)', 'DLASDA',n,sqre,trial,'INFO',info,ok
              if(.not.ok) failures=failures+1
            end do
          end do
        end do
    end subroutine check_lasda
end program test_dbdsdc_compact_init
