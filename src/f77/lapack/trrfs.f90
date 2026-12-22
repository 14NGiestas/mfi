module f77_lapack_trrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for TRRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_trrfs]], [[strrfs]], [[dtrrfs]], [[ctrrfs]], [[ztrrfs]].
interface f77_trrfs
!> Original interface for STRRFS
!> See also: [[mfi_trrfs]], [[trrfs]].
!> STRRFS provides error bounds for the solution of a
!> triangular linear system.
pure subroutine strrfs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(in) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DTRRFS
!> See also: [[mfi_trrfs]], [[trrfs]].
!> DTRRFS provides error bounds for the solution of a
!> triangular linear system.
pure subroutine dtrrfs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx, ferr, berr, &
                         work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(in) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CTRRFS
!> See also: [[mfi_trrfs]], [[trrfs]].
!> CTRRFS provides error bounds for the solution of a
!> triangular linear system.
pure subroutine ctrrfs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL32), intent(in) :: a(lda,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(in) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZTRRFS
!> See also: [[mfi_trrfs]], [[trrfs]].
!> ZTRRFS provides error bounds for the solution of a
!> triangular linear system.
pure subroutine ztrrfs(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx, ferr, berr, &
                         work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    character, intent(in) :: trans
    character, intent(in) :: diag
    complex(REAL64), intent(in) :: a(lda,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(in) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

