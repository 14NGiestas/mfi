module f77_lapack_gebrd
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEBRD.
!> Supports s, d, c, z.
!> See also: [[mfi_gebrd]], [[sgebrd]], [[dgebrd]], [[cgebrd]], [[zgebrd]].
interface f77_gebrd
!> Original interface for SGEBRD
!> See also: [[mfi_gebrd]], [[gebrd]].
!> SGEBRD reduces a general matrix to bidiagonal form.
pure subroutine sgebrd(m, n, a, lda, d, e, tauq, taup, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGEBRD
!> See also: [[mfi_gebrd]], [[gebrd]].
!> DGEBRD reduces a general matrix to bidiagonal form.
pure subroutine dgebrd(m, n, a, lda, d, e, tauq, taup, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGEBRD
!> See also: [[mfi_gebrd]], [[gebrd]].
!> CGEBRD reduces a general matrix to bidiagonal form.
pure subroutine cgebrd(m, n, a, lda, d, e, tauq, taup, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGEBRD
!> See also: [[mfi_gebrd]], [[gebrd]].
!> ZGEBRD reduces a general matrix to bidiagonal form.
pure subroutine zgebrd(m, n, a, lda, d, e, tauq, taup, work, lwork, info)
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
    integer, intent(in) :: lwork
end subroutine
end interface
end module

