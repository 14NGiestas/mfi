module f77_lapack_geqp3
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEQP3.
!> Supports s, d, c, z.
!> See also: [[mfi_geqp3]], [[sgeqp3]], [[dgeqp3]], [[cgeqp3]], [[zgeqp3]].
interface f77_geqp3
!> Original interface for SGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> SGEQP3 computes a QR factorization with column pivoting.
pure subroutine sgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: work(*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> DGEQP3 computes a QR factorization with column pivoting.
pure subroutine dgeqp3(m, n, a, lda, jpvt, tau, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: work(*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> CGEQP3 computes a QR factorization with column pivoting.
pure subroutine cgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: work(*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    real(REAL32), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEQP3
!> See also: [[mfi_geqp3]], [[geqp3]].
!> ZGEQP3 computes a QR factorization with column pivoting.
pure subroutine zgeqp3(m, n, a, lda, jpvt, tau, work, lwork, rwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: work(*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(inout) :: jpvt(*)
    real(REAL64), intent(out) :: rwork(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
end subroutine
end interface
end module

