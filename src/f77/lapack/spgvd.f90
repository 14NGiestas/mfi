module f77_lapack_spgvd
    use iso_fortran_env
    implicit none

!> Generic old style interface for SPGVD.
!> Supports s, d.
!> See also: [[mfi_spgvd]], [[sspgvd]], [[dspgvd]].
interface f77_spgvd
!> Original interface for SSPGVD
!> See also: [[mfi_spgvd]], [[spgvd]].
!> SSPGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric/Hermitian-definite eigenproblem, with both
!> matrices in packed storage, using divide and conquer.
pure subroutine sspgvd(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL32), intent(inout) :: ap(*)
    real(REAL32), intent(inout) :: bp(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSPGVD
!> See also: [[mfi_spgvd]], [[spgvd]].
!> DSPGVD computes all eigenvalues and, optionally, eigenvectors
!> of a generalized symmetric/Hermitian-definite eigenproblem, with both
!> matrices in packed storage, using divide and conquer.
pure subroutine dspgvd(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, lwork, &
                         iwork, liwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    integer, intent(in) :: liwork
    real(REAL64), intent(inout) :: ap(*)
    real(REAL64), intent(inout) :: bp(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(inout) :: iwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

