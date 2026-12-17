module f77_lapack_gbsvx
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBSVX.
!> Supports s, d, c, z.
!> See also: [[mfi_gbsvx]], [[sgbsvx]], [[dgbsvx]], [[cgbsvx]], [[zgbsvx]].
interface f77_gbsvx
!> Original interface for SGBSVX
!> See also: [[mfi_gbsvx]], [[gbsvx]].
!> SGBSVX solves a general banded system and also returns the
!> equilibrated LU factorization, a reciprocal condition estimate and
!> forward/backward error bounds.
pure subroutine sgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, &
                         ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, &
                         berr, work, &
                         iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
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
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(inout) :: r(*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for DGBSVX
!> See also: [[mfi_gbsvx]], [[gbsvx]].
!> DGBSVX solves a general banded system and also returns the
!> equilibrated LU factorization, a reciprocal condition estimate and
!> forward/backward error bounds.
pure subroutine dgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, &
                         ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, &
                         berr, work, &
                         iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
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
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(inout) :: r(*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for CGBSVX
!> See also: [[mfi_gbsvx]], [[gbsvx]].
!> CGBSVX solves a general banded system and also returns the
!> equilibrated LU factorization, a reciprocal condition estimate and
!> forward/backward error bounds.
pure subroutine cgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, &
                         ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, &
                         berr, work, &
                         rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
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
    integer, intent(inout) :: ipiv(*)
    real(REAL32), intent(inout) :: r(*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(out) :: rcond
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
!> Original interface for ZGBSVX
!> See also: [[mfi_gbsvx]], [[gbsvx]].
!> ZGBSVX solves a general banded system and also returns the
!> equilibrated LU factorization, a reciprocal condition estimate and
!> forward/backward error bounds.
pure subroutine zgbsvx(fact, trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, &
                         ipiv, equed, r, c, b, ldb, x, ldx, rcond, ferr, &
                         berr, work, &
                         rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: fact
    character, intent(in) :: trans
    character, intent(inout) :: equed
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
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
    integer, intent(inout) :: ipiv(*)
    real(REAL64), intent(inout) :: r(*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(out) :: rcond
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
end subroutine
end interface
end module

