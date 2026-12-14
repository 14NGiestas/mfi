module f77_lapack_hetrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for HETRD.
!> Supports c, z.
!> See also: [[mfi_hetrd]], [[chetrd]], [[zhetrd]].
interface f77_hetrd
!> Original interface for CHETRD
!> See also: [[mfi_hetrd]], [[hetrd]].
!> CHETRD reduces a symmetric/Hermitian matrix to tridiagonal form.
pure subroutine chetrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: tau(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZHETRD
!> See also: [[mfi_hetrd]], [[hetrd]].
!> ZHETRD reduces a symmetric/Hermitian matrix to tridiagonal form.
pure subroutine zhetrd(uplo, n, a, lda, d, e, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: tau(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

