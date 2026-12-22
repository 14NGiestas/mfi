module f77_lapack_gtrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for GTRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_gtrfs]], [[sgtrfs]], [[dgtrfs]], [[cgtrfs]], [[zgtrfs]].
interface f77_gtrfs
!> Original interface for SGTRFS
!> See also: [[mfi_gtrfs]], [[gtrfs]].
!> SGTRFS refines the solution of a tridiagonal linear system and
!> computes error bounds.
pure subroutine sgtrfs(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, &
                         ferr, berr, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: dl(*)
    real(REAL32), intent(in) :: d(*)
    real(REAL32), intent(in) :: du(*)
    real(REAL32), intent(in) :: dlf(*)
    real(REAL32), intent(in) :: df(*)
    real(REAL32), intent(in) :: duf(*)
    real(REAL32), intent(in) :: du2(*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DGTRFS
!> See also: [[mfi_gtrfs]], [[gtrfs]].
!> DGTRFS refines the solution of a tridiagonal linear system and
!> computes error bounds.
pure subroutine dgtrfs(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, &
                         ferr, berr, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: dl(*)
    real(REAL64), intent(in) :: d(*)
    real(REAL64), intent(in) :: du(*)
    real(REAL64), intent(in) :: dlf(*)
    real(REAL64), intent(in) :: df(*)
    real(REAL64), intent(in) :: duf(*)
    real(REAL64), intent(in) :: du2(*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CGTRFS
!> See also: [[mfi_gtrfs]], [[gtrfs]].
!> CGTRFS refines the solution of a tridiagonal linear system and
!> computes error bounds.
pure subroutine cgtrfs(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, &
                         ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: dl(*)
    complex(REAL32), intent(in) :: d(*)
    complex(REAL32), intent(in) :: du(*)
    complex(REAL32), intent(in) :: dlf(*)
    complex(REAL32), intent(in) :: df(*)
    complex(REAL32), intent(in) :: duf(*)
    complex(REAL32), intent(in) :: du2(*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZGTRFS
!> See also: [[mfi_gtrfs]], [[gtrfs]].
!> ZGTRFS refines the solution of a tridiagonal linear system and
!> computes error bounds.
pure subroutine zgtrfs(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, ldb, x, ldx, &
                         ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: dl(*)
    complex(REAL64), intent(in) :: d(*)
    complex(REAL64), intent(in) :: du(*)
    complex(REAL64), intent(in) :: dlf(*)
    complex(REAL64), intent(in) :: df(*)
    complex(REAL64), intent(in) :: duf(*)
    complex(REAL64), intent(in) :: du2(*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

