module f77_lapack_gesvdx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GESVDX.
!> Supports s, d, c, z.
!> See also: [[mfi_gesvdx]], [[sgesvdx]], [[dgesvdx]], [[cgesvdx]], [[zgesvdx]].
interface f77_gesvdx
!> Original interface for SGESVDX
!> See also: [[mfi_gesvdx]], [[gesvdx]].
!> SGESVDX computes selected singular values and, optionally,
!> singular vectors of a general matrix.
pure subroutine sgesvdx(jobu, jobvt, range, m, n, a, lda, vl, vu, il, iu, ns, &
                         s, u, ldu, vt, ldvt, work, lwork, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    character, intent(in) :: range
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGESVDX
!> See also: [[mfi_gesvdx]], [[gesvdx]].
!> DGESVDX computes selected singular values and, optionally,
!> singular vectors of a general matrix.
pure subroutine dgesvdx(jobu, jobvt, range, m, n, a, lda, vl, vu, il, iu, ns, &
                         s, u, ldu, vt, ldvt, work, lwork, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    character, intent(in) :: range
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGESVDX
!> See also: [[mfi_gesvdx]], [[gesvdx]].
!> CGESVDX computes selected singular values and, optionally,
!> singular vectors of a general matrix.
pure subroutine cgesvdx(jobu, jobvt, range, m, n, a, lda, vl, vu, il, iu, ns, &
                         s, u, ldu, vt, ldvt, work, lwork, &
                         rwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    character, intent(in) :: range
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    complex(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: s(*)
    complex(REAL32), intent(out) :: u(ldu,*)
    complex(REAL32), intent(out) :: vt(ldvt,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGESVDX
!> See also: [[mfi_gesvdx]], [[gesvdx]].
!> ZGESVDX computes selected singular values and, optionally,
!> singular vectors of a general matrix.
pure subroutine zgesvdx(jobu, jobvt, range, m, n, a, lda, vl, vu, il, iu, ns, &
                         s, u, ldu, vt, ldvt, work, lwork, &
                         rwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobu
    character, intent(in) :: jobvt
    character, intent(in) :: range
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    complex(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: s(*)
    complex(REAL64), intent(out) :: u(ldu,*)
    complex(REAL64), intent(out) :: vt(ldvt,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: ns
    integer, intent(out) :: iwork(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

