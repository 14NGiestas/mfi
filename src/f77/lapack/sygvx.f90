module f77_lapack_sygvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for SYGVX.
!> Supports s, d.
!> See also: [[mfi_sygvx]], [[ssygvx]], [[dsygvx]].
interface f77_sygvx
!> Original interface for SSYGVX
!> See also: [[mfi_sygvx]], [[sygvx]].
!> SSYGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian generalized eigenproblem.
pure subroutine ssygvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, lwork, &
                         iwork, ifail, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    real(REAL32), intent(in) :: vl
    real(REAL32), intent(in) :: vu
    real(REAL32), intent(in) :: abstol
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: w(*)
    real(REAL32), intent(out) :: z(ldz,*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DSYGVX
!> See also: [[mfi_sygvx]], [[sygvx]].
!> DSYGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian generalized eigenproblem.
pure subroutine dsygvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, lwork, &
                         iwork, ifail, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: jobz
    character, intent(in) :: range
    character, intent(in) :: uplo
    integer, intent(in) :: itype
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: il
    integer, intent(in) :: iu
    integer, intent(in) :: ldz
    integer, intent(in) :: lwork
    real(REAL64), intent(in) :: vl
    real(REAL64), intent(in) :: vu
    real(REAL64), intent(in) :: abstol
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: w(*)
    real(REAL64), intent(out) :: z(ldz,*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

