module f77_lapack_sptri
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPTRI.
!> Supports s, d, c, z.
!> See also: [[mfi_sptri]], [[ssptri]], [[dsptri]], [[csptri]], [[zsptri]].
interface f77_sptri
!> Original interface for SSPTRI
!> See also: [[mfi_sptri]], [[sptri]].
!> SSPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine ssptri(uplo, n, ap, ipiv, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPTRI
!> See also: [[mfi_sptri]], [[sptri]].
!> DSPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine dsptri(uplo, n, ap, ipiv, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CSPTRI
!> See also: [[mfi_sptri]], [[sptri]].
!> CSPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine csptri(uplo, n, ap, ipiv, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    complex(REAL32), intent(inout) :: ap(*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZSPTRI
!> See also: [[mfi_sptri]], [[sptri]].
!> ZSPTRI computes the inverse of a symmetric/Hermitian
!> indefinite matrix in packed storage using the factorization from
!> ?PTRF.
pure subroutine zsptri(uplo, n, ap, ipiv, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ipiv(*)
    complex(REAL64), intent(inout) :: ap(*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

