module f77_lapack_hegvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for HEGVX.
!> Supports c, z.
!> See also: [[mfi_hegvx]], [[chegvx]], [[zhegvx]].
interface f77_hegvx
!> Original interface for CHEGVX
!> See also: [[mfi_hegvx]], [[hegvx]].
!> CHEGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian generalized eigenproblem.
pure subroutine chegvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, lwork, &
                         rwork, iwork, ifail, info)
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
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(out) :: w(*)
    complex(REAL32), intent(out) :: z(ldz,*)
    complex(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZHEGVX
!> See also: [[mfi_hegvx]], [[hegvx]].
!> ZHEGVX computes selected eigenvalues and, optionally,
!> eigenvectors of a symmetric/Hermitian generalized eigenproblem.
pure subroutine zhegvx(itype, jobz, range, uplo, n, a, lda, b, ldb, vl, vu, &
                         il, iu, abstol, m, w, z, ldz, work, lwork, &
                         rwork, iwork, ifail, info)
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
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(out) :: w(*)
    complex(REAL64), intent(out) :: z(ldz,*)
    complex(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: m
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: ifail(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

