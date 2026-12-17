module f77_lapack_pbsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for PBSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_pbsvx]], [[spbsvx]], [[dpbsvx]], [[cpbsvx]], [[zpbsvx]].
interface f77_pbsvx
!> Original interface for SPBSVX
!> See also: [[mfi_pbsvx]], [[pbsvx]].
!> SPBSVX solves a symmetric/Hermitian positive definite banded
!> system and also returns the equilibrated Cholesky factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine spbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, &
                         s, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL32), intent(inout) :: ab(ldab,*)
    real(REAL32), intent(inout) :: afb(ldafb,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: x(ldx,*)
    real(REAL32), intent(inout) :: s(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DPBSVX
!> See also: [[mfi_pbsvx]], [[pbsvx]].
!> DPBSVX solves a symmetric/Hermitian positive definite banded
!> system and also returns the equilibrated Cholesky factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine dpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, &
                         s, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    real(REAL64), intent(inout) :: ab(ldab,*)
    real(REAL64), intent(inout) :: afb(ldafb,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: x(ldx,*)
    real(REAL64), intent(inout) :: s(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CPBSVX
!> See also: [[mfi_pbsvx]], [[pbsvx]].
!> CPBSVX solves a symmetric/Hermitian positive definite banded
!> system and also returns the equilibrated Cholesky factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine cpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, &
                         s, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL32), intent(inout) :: ab(ldab,*)
    complex(REAL32), intent(inout) :: afb(ldafb,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: x(ldx,*)
    real(REAL32), intent(inout) :: s(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZPBSVX
!> See also: [[mfi_pbsvx]], [[pbsvx]].
!> ZPBSVX solves a symmetric/Hermitian positive definite banded
!> system and also returns the equilibrated Cholesky factorization, a
!> reciprocal condition estimate and forward/backward error bounds.
pure subroutine zpbsvx(fact, uplo, n, kd, nrhs, ab, ldab, afb, ldafb, equed, &
                         s, b, ldb, x, ldx, rcond, ferr, berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: uplo
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kd
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
    complex(REAL64), intent(inout) :: ab(ldab,*)
    complex(REAL64), intent(inout) :: afb(ldafb,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: x(ldx,*)
    real(REAL64), intent(inout) :: s(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

