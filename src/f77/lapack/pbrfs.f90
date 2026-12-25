module f77_lapack_pbrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_pbrfs]], [[spbrfs]], [[dpbrfs]], [[cpbrfs]], [[zpbrfs]].
interface f77_pbrfs
!> Original interface for SPBRFS
!> See also: [[mfi_pbrfs]], [[pbrfs]].
!> SPBRFS refines the solution of a banded symmetric/Hermitian
!> positive definite system and provides error bounds.
pure subroutine spbrfs(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: afb(ldafb,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPBRFS
!> See also: [[mfi_pbrfs]], [[pbrfs]].
!> DPBRFS refines the solution of a banded symmetric/Hermitian
!> positive definite system and provides error bounds.
pure subroutine dpbrfs(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: afb(ldafb,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPBRFS
!> See also: [[mfi_pbrfs]], [[pbrfs]].
!> CPBRFS refines the solution of a banded symmetric/Hermitian
!> positive definite system and provides error bounds.
pure subroutine cpbrfs(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(in) :: afb(ldafb,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    complex(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPBRFS
!> See also: [[mfi_pbrfs]], [[pbrfs]].
!> ZPBRFS refines the solution of a banded symmetric/Hermitian
!> positive definite system and provides error bounds.
pure subroutine zpbrfs(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx, ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: uplo
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(in) :: afb(ldafb,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    complex(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

