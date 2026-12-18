module f77_lapack_sbgv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBGV.
!> Supports s, d.
!> See also: [[mfi_sbgv]], [[ssbgv]], [[dsbgv]].
interface f77_sbgv
!> Original interface for SSBGV
!> See also: [[mfi_sbgv]], [[sbgv]].
!> SSBGV solves the generalized symmetric/Hermitian-definite
!> banded eigenproblem \( A x = \lambda B x \).
pure subroutine ssbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, &
                         work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: bb(ldbb,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBGV
!> See also: [[mfi_sbgv]], [[sbgv]].
!> DSBGV solves the generalized symmetric/Hermitian-definite
!> banded eigenproblem \( A x = \lambda B x \).
pure subroutine dsbgv(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, &
                         work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldz
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: bb(ldbb,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

