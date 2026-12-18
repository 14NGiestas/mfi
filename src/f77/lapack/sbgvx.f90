module f77_lapack_sbgvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SBGVX.
!> Supports s, d.
!> See also: [[mfi_sbgvx]], [[ssbgvx]], [[dsbgvx]].
interface f77_sbgvx
!> Original interface for SSBGVX
!> See also: [[mfi_sbgvx]], [[sbgvx]].
!> SSBGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian definite eigenproblem
!> with both matrices banded.
pure subroutine ssbgvx(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldq
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: bb(ldbb,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: q(ldq,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSBGVX
!> See also: [[mfi_sbgvx]], [[sbgvx]].
!> DSBGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian definite eigenproblem
!> with both matrices banded.
pure subroutine dsbgvx(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: ka
    integer, intent(in) :: kb
    integer, intent(in) :: ldab
    integer, intent(in) :: ldbb
    integer, intent(in) :: ldq
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: bb(ldbb,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: q(ldq,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

