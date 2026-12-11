module f77_lapack_sptrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPTRF.
!> Supports s, d, c, z.
!> See also: [[mfi_sptrf]], [[ssptrf]], [[dsptrf]], [[csptrf]], [[zsptrf]].
interface f77_sptrf
!> Original interface for SSPTRF
!> See also: [[mfi_sptrf]], [[sptrf]].
!> SSPTRF computes the Bunch-Kaufman factorization of a symmetric
!> indefinite matrix in packed storage.
pure subroutine ssptrf(uplo, n, ap, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for DSPTRF
!> See also: [[mfi_sptrf]], [[sptrf]].
!> DSPTRF computes the Bunch-Kaufman factorization of a symmetric
!> indefinite matrix in packed storage.
pure subroutine dsptrf(uplo, n, ap, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for CSPTRF
!> See also: [[mfi_sptrf]], [[sptrf]].
!> CSPTRF computes the Bunch-Kaufman factorization of a symmetric
!> indefinite matrix in packed storage.
pure subroutine csptrf(uplo, n, ap, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZSPTRF
!> See also: [[mfi_sptrf]], [[sptrf]].
!> ZSPTRF computes the Bunch-Kaufman factorization of a symmetric
!> indefinite matrix in packed storage.
pure subroutine zsptrf(uplo, n, ap, ipiv, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    complex(REAL64), intent(inout) :: ap(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
end interface
end module

