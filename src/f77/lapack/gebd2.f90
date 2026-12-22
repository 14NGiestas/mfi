module f77_lapack_gebd2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEBD2.
!> Supports s, d, c, z.
!> See also: [[mfi_gebd2]], [[sgebd2]], [[dgebd2]], [[cgebd2]], [[zgebd2]].
interface f77_gebd2
!> Original interface for SGEBD2
!> See also: [[mfi_gebd2]], [[gebd2]].
!> SGEBD2 reduces a general matrix to bidiagonal form
!> (unblocked).
pure subroutine sgebd2(m, n, a, lda, d, e, tauq, taup, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: tauq(*)
    real(REAL32), intent(out) :: taup(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGEBD2
!> See also: [[mfi_gebd2]], [[gebd2]].
!> DGEBD2 reduces a general matrix to bidiagonal form
!> (unblocked).
pure subroutine dgebd2(m, n, a, lda, d, e, tauq, taup, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: tauq(*)
    real(REAL64), intent(out) :: taup(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGEBD2
!> See also: [[mfi_gebd2]], [[gebd2]].
!> CGEBD2 reduces a general matrix to bidiagonal form
!> (unblocked).
pure subroutine cgebd2(m, n, a, lda, d, e, tauq, taup, work, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: tauq(*)
    complex(REAL32), intent(out) :: taup(*)
    real(REAL32), intent(out) :: d(*)
    real(REAL32), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGEBD2
!> See also: [[mfi_gebd2]], [[gebd2]].
!> ZGEBD2 reduces a general matrix to bidiagonal form
!> (unblocked).
pure subroutine zgebd2(m, n, a, lda, d, e, tauq, taup, work, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: tauq(*)
    complex(REAL64), intent(out) :: taup(*)
    real(REAL64), intent(out) :: d(*)
    real(REAL64), intent(out) :: e(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

