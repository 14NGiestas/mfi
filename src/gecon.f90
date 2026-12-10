module f77_lapack_gecon
    use iso_fortran_env
    implicit none

!> Generic old style interface for GECON.
!> Supports s, d, c, z.
!> See also: [[mfi_gecon]], [[sgecon]], [[dgecon]], [[cgecon]], [[zgecon]].
interface f77_gecon
!> Original interface for SGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> SGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine sgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> DGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine dgecon(norm, n, a, lda, anorm, rcond, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> CGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine cgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: norm
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGECON
!> See also: [[mfi_gecon]], [[gecon]].
!> ZGECON estimates the reciprocal of the condition number of a
!> general matrix, using the LU factorization computed by ?getrf.
pure subroutine zgecon(norm, n, a, lda, anorm, rcond, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: norm
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(inout) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

