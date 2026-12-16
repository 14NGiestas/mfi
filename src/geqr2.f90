module f77_lapack_geqr2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEQR2.
!> Supports s, d, c, z.
!> See also: [[mfi_geqr2]], [[sgeqr2]], [[dgeqr2]], [[cgeqr2]], [[zgeqr2]].
interface f77_geqr2
!> Original interface for SGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine sgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    real(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine dgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    real(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine cgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    complex(REAL32), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGEQR2
!> See also: [[mfi_geqr2]], [[geqr2]].
pure subroutine zgeqr2(m,n,a,lda,tau,work,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    complex(REAL64), intent(inout) :: work(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

