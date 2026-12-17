module f77_lapack_gesdd
    use iso_fortran_env
    implicit none

!> Generic old style interface for GESDD.
!> Supports s, d, c, z.
!> See also: [[mfi_gesdd]], [[sgesdd]], [[dgesdd]], [[cgesdd]], [[zgesdd]].
interface f77_gesdd
!> Original interface for SGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> SGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine sgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: u(ldu,*)
    real(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: s(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> DGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine dgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: u(ldu,*)
    real(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: s(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> CGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine cgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: u(ldu,*)
    complex(REAL32), intent(out) :: vt(ldvt,*)
    real(REAL32), intent(out) :: s(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGESDD
!> See also: [[mfi_gesdd]], [[gesdd]].
!> ZGESDD computes the singular value decomposition using a
!> divide and conquer algorithm.
pure subroutine zgesdd(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, rwork, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: u(ldu,*)
    complex(REAL64), intent(out) :: vt(ldvt,*)
    real(REAL64), intent(out) :: s(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldu
    integer, intent(in) :: ldvt
    integer, intent(in) :: lwork
end subroutine
end interface
end module

