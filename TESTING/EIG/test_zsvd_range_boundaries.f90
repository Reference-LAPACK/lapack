! Check RANGE='V' endpoint selection for the complex*16 dense SVDs
! (issue #1492).  The documented interval is [VL,VU).
program test_zsvd_range_boundaries
  use, intrinsic :: iso_fortran_env, only: dp => real64
  implicit none
  integer, parameter :: lwork = 1000
  real(dp), parameter :: canary = 12345.0_dp
  complex(dp) :: a(2,2), u(2,2), vt(2,2), work(lwork), original
  real(dp) :: s_guard(4), rwork(lwork), vl, vu, tol
  integer :: iwork(lwork), iroutine, icase, n, ns, info, expected_ns
  integer :: failures
  character(10) :: routine
  character :: jobz
  external :: zgesvdx, zgesvdmr3

  failures = 0
  tol = 100.0_dp*epsilon(1.0_dp)
  do iroutine = 1, 2
    do icase = 1, 4
      a = cmplx(0.0_dp,0.0_dp,dp)
      u = cmplx(0.0_dp,0.0_dp,dp)
      vt = cmplx(0.0_dp,0.0_dp,dp)
      s_guard = canary
      n = 1
      expected_ns = 1
      vl = 2.0_dp
      vu = 3.0_dp
      jobz = 'N'
      original = cmplx(0.0_dp,2.0_dp,dp)
      a(1,1) = original

      select case (icase)
      case (2)
        ! The upper endpoint is excluded.
        vl = 1.0_dp
        vu = 2.0_dp
        expected_ns = 0
      case (3)
        ! Zero is included when VL is zero.
        n = 2
        vl = 0.0_dp
        vu = 1.0_dp
        expected_ns = 1
        a(1,1) = cmplx(0.0_dp,0.0_dp,dp)
        a(2,2) = cmplx(2.0_dp,0.0_dp,dp)
      case (4)
        ! The 1x1 complex singular vectors reconstruct the input.
        jobz = 'V'
      end select

      if (iroutine == 1) then
        routine = 'ZGESVDX'
        call zgesvdx(jobz,jobz,'V',n,n,a,2,vl,vu,1,n,ns, &
                     s_guard(2),u,2,vt,2,work,lwork,rwork,iwork,info)
      else
        routine = 'ZGESVDMR3'
        call zgesvdmr3(jobz,jobz,'V',n,n,a,2,vl,vu,1,n,ns, &
                       s_guard(2),u,2,vt,2,work,lwork,rwork,iwork,info)
      end if

      if (info /= 0 .or. ns /= expected_ns) then
        print *, trim(routine), ' case=', icase, ' INFO=', info, &
                 ' NS=', ns, ' expected NS=', expected_ns
        failures = failures + 1
      end if
      if (s_guard(1) /= canary .or. any(s_guard(n+2:4) /= canary)) then
        print *, trim(routine), ' wrote beyond S, case=', icase
        failures = failures + 1
      end if
      if (info /= 0 .or. ns /= expected_ns) cycle
      if (icase == 3) then
        if (abs(s_guard(2)) > tol) then
          print *, trim(routine), ' wrong zero-range values'
          failures = failures + 1
        end if
      else if (ns == 1) then
        if (abs(s_guard(2)-2.0_dp) > tol) then
          print *, trim(routine), ' wrong endpoint value, case=', icase
          failures = failures + 1
        end if
      end if
      if (icase == 4 .and. ns == 1) then
        if (abs(u(1,1)*cmplx(s_guard(2),0.0_dp,dp)*vt(1,1) - &
                original) > tol .or. abs(abs(u(1,1))-1.0_dp) > tol .or. &
            abs(abs(vt(1,1))-1.0_dp) > tol) then
          print *, trim(routine), ' wrong 1x1 vectors'
          failures = failures + 1
        end if
      end if
    end do
  end do

  call check_scaled_range(failures)
  print '(a,i0)', 'ZSVD range boundary failures = ', failures
  if (failures /= 0) stop 1

contains

  ! The drivers scale a matrix with very small or very large entries, and
  ! have to apply the same scaling to VL and VU.
  subroutine check_scaled_range(failures)
    integer, intent(inout) :: failures
    integer, parameter :: exponents(2) = [-600, 600]
    complex(dp) :: a(3,3), u(4,3), vt(3,3), w(lwork)
    real(dp) :: s(4), expected(3), vl, vu, scale, smin, rw(lwork)
    integer :: iw(lwork), iroutine, iscale, icase, i, ns, info, expected_ns

    do iroutine = 1, 2
      do iscale = 1, 2
        scale = 2.0_dp**exponents(iscale)
        do icase = 1, 7
          smin = scale
          expected = [4.0_dp, 2.0_dp, 1.0_dp]*scale
          select case (icase)
          case (1)
            vl = 3.0_dp*scale
            vu = 5.0_dp*scale
            expected_ns = 1
          case (2)
            vl = 0.0_dp
            vu = 3.0_dp*scale
            expected(1:2) = expected(2:3)
            expected_ns = 2
          case (3)
            ! VU must not overflow when it is scaled.
            vl = 1.5_dp*scale
            vu = huge(1.0_dp)
            expected_ns = 2
          case (4)
            ! The interval is above all singular values.
            vl = 0.5_dp*huge(1.0_dp)
            vu = huge(1.0_dp)
            expected_ns = 0
          case (5)
            ! VL > 0 excludes a zero singular value.
            smin = 0.0_dp
            vl = tiny(1.0_dp)
            vu = huge(1.0_dp)
            expected_ns = 2
          case (6)
            ! VL = 0 includes a zero singular value.
            smin = 0.0_dp
            vl = 0.0_dp
            vu = scale
            expected(1) = 0.0_dp
            expected_ns = 1
          case (7)
            ! The interval is below all singular values.
            vl = 0.0_dp
            vu = tiny(1.0_dp)
            expected_ns = 0
          end select
          a = 0.0_dp
          a(1,1) = smin
          a(2,2) = 2.0_dp*scale
          a(3,3) = 4.0_dp*scale
          ns = -1
          if (iroutine == 1) then
            call zgesvdx('V','V','V',3,3,a,3,vl,vu,1,3,ns,s,u,4, &
                         vt,3,w,lwork,rw,iw,info)
          else
            call zgesvdmr3('V','V','V',3,3,a,3,vl,vu,1,3,ns,s,u,4, &
                           vt,3,w,lwork,rw,iw,info)
          end if
          if (info /= 0 .or. ns /= expected_ns) then
            print *, 'Scaled range routine=', iroutine, ' exponent=', &
                     exponents(iscale), ' case=', icase, ' INFO=', info, &
                     ' NS=', ns, ' expected NS=', expected_ns
            failures = failures + 1
            cycle
          end if
          do i = 1, ns
            if (.not.(abs(s(i)/scale-expected(i)/scale) <= &
                      100.0_dp*epsilon(1.0_dp))) then
              print *, 'Scaled range routine=', iroutine, ' exponent=', &
                       exponents(iscale), ' case=', icase, ' S=', s(i), &
                       ' expected=', expected(i)
              failures = failures + 1
            end if
          end do
        end do
      end do
    end do
  end subroutine
end program
