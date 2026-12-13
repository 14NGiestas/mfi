module f77_lapack_spgv
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPGV.
!> Supports s, d.
!> See also: [[mfi_spgv]], [[sspgv]], [[dspgv]].
interface f77_spgv
!> Original interface for SSPGV
!> See also: [[mfi_spgv]], [[spgv]].
!> SSPGV computes eigenvalues and, optionally, eigenvectors of a
!> generalized symmetric/Hermitian eigenproblem in packed storage.
pure subroutine sspgv(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: bp(*)
    real(REAL32), intent(inout) :: z(ldz,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
!> Original interface for DSPGV
!> See also: [[mfi_spgv]], [[spgv]].
!> DSPGV computes eigenvalues and, optionally, eigenvectors of a
!> generalized symmetric/Hermitian eigenproblem in packed storage.
pure subroutine dspgv(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: bp(*)
    real(REAL64), intent(inout) :: z(ldz,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    integer, intent(out) :: info
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
end subroutine
end interface
end module

