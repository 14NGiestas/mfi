module f77_lapack_spgvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPGVX.
!> Supports s, d.
!> See also: [[mfi_spgvx]], [[sspgvx]], [[dspgvx]].
interface f77_spgvx
!> Original interface for SSPGVX
!> See also: [[mfi_spgvx]], [[spgvx]].
!> SSPGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian-definite eigenproblem
!> with both matrices in packed storage.
pure subroutine sspgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w, &
                         z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: bp(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPGVX
!> See also: [[mfi_spgvx]], [[spgvx]].
!> DSPGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a generalized symmetric/Hermitian-definite eigenproblem
!> with both matrices in packed storage.
pure subroutine dspgvx(itype, jobz, range, uplo, n, ap, bp, vl, vu, il, iu, abstol, m, w, &
                         z, ldz, work, &
                         iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: bp(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

