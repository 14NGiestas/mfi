module f77_lapack_syevx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYEVX.
!> Supports s, d.
!> See also: [[mfi_syevx]], [[ssyevx]], [[dsyevx]].
interface f77_syevx
!> Original interface for SSYEVX
!> See also: [[mfi_syevx]], [[syevx]].
!> SSYEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric matrix.
pure subroutine ssyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, &
                         m, w, z, ldz, work, lwork, iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSYEVX
!> See also: [[mfi_syevx]], [[syevx]].
!> DSYEVX computes selected eigenvalues and, optionally,
!> eigenvectors of a real symmetric matrix.
pure subroutine dsyevx(jobz, range, uplo, n, a, lda, vl, vu, il, iu, abstol, &
                         m, w, z, ldz, work, lwork, iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

