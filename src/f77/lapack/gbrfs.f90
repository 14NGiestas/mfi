module f77_lapack_gbrfs
    use iso_fortran_env
    implicit none

!> Generic old style interface for GBRFS.
!> Supports s, d, c, z.
!> See also: [[mfi_gbrfs]], [[sgbrfs]], [[dgbrfs]], [[cgbrfs]], [[zgbrfs]].
interface f77_gbrfs
!> Original interface for SGBRFS
!> See also: [[mfi_gbrfs]], [[gbrfs]].
!> SGBRFS refines the solution of a band linear system and
!> computes error bounds.
pure subroutine sgbrfs(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, b, ldb, &
                         x, ldx, ferr, berr, work, iwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: afb(ldafb,*)
    real(REAL32), intent(in) :: b(ldb,*)
    real(REAL32), intent(inout) :: x(ldx,*)
    real(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for DGBRFS
!> See also: [[mfi_gbrfs]], [[gbrfs]].
!> DGBRFS refines the solution of a band linear system and
!> computes error bounds.
pure subroutine dgbrfs(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, b, ldb, &
                         x, ldx, ferr, berr, work, iwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: afb(ldafb,*)
    real(REAL64), intent(in) :: b(ldb,*)
    real(REAL64), intent(inout) :: x(ldx,*)
    real(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    integer, intent(out) :: iwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for CGBRFS
!> See also: [[mfi_gbrfs]], [[gbrfs]].
!> CGBRFS refines the solution of a band linear system and
!> computes error bounds.
pure subroutine cgbrfs(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, b, ldb, &
                         x, ldx, ferr, berr, work, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    character, intent(in) :: trans
    complex(REAL32), intent(in) :: ab(ldab,*)
    complex(REAL32), intent(in) :: afb(ldafb,*)
    complex(REAL32), intent(in) :: b(ldb,*)
    complex(REAL32), intent(inout) :: x(ldx,*)
    complex(REAL32), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL32), intent(out) :: ferr(*)
    real(REAL32), intent(out) :: berr(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
!> Original interface for ZGBRFS
!> See also: [[mfi_gbrfs]], [[gbrfs]].
!> ZGBRFS refines the solution of a band linear system and
!> computes error bounds.
pure subroutine zgbrfs(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv, b, ldb, &
                         x, ldx, ferr, berr, work, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    character, intent(in) :: trans
    complex(REAL64), intent(in) :: ab(ldab,*)
    complex(REAL64), intent(in) :: afb(ldafb,*)
    complex(REAL64), intent(in) :: b(ldb,*)
    complex(REAL64), intent(inout) :: x(ldx,*)
    complex(REAL64), intent(out) :: work(*)
    integer, intent(in) :: ipiv(*)
    real(REAL64), intent(out) :: ferr(*)
    real(REAL64), intent(out) :: berr(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: n
    integer, intent(in) :: kl
    integer, intent(in) :: ku
    integer, intent(in) :: nrhs
    integer, intent(in) :: ldab
    integer, intent(in) :: ldafb
    integer, intent(in) :: ldb
    integer, intent(in) :: ldx
end subroutine
end interface
end module

