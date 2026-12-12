module f77_lapack_hptrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for HPTRF.
!> Supports c, z.
!> See also: [[mfi_hptrf]], [[chptrf]], [[zhptrf]].
interface f77_hptrf
!> Original interface for CHPTRF
!> See also: [[mfi_hptrf]], [[hptrf]].
!> CHPTRF computes the Bunch-Kaufman factorization of a Hermitian
!> indefinite matrix in packed storage.
pure subroutine chptrf(uplo, n, ap, ipiv, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    complex(REAL32), intent(inout) :: ap(*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
end subroutine
!> Original interface for ZHPTRF
!> See also: [[mfi_hptrf]], [[hptrf]].
!> ZHPTRF computes the Bunch-Kaufman factorization of a Hermitian
!> indefinite matrix in packed storage.
pure subroutine zhptrf(uplo, n, ap, ipiv, info)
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

