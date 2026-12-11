module f77_lapack_geqrf
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEQRF.
!> Supports s, d, c, z.
!> See also: [[mfi_geqrf]], [[sgeqrf]], [[dgeqrf]], [[cgeqrf]], [[zgeqrf]].
interface f77_geqrf
!> Original interface for SGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine sgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for DGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine dgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    real(REAL64), intent(inout) :: work(*)
end subroutine
!> Original interface for CGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine cgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL32), intent(inout) :: work(*)
end subroutine
!> Original interface for ZGEQRF
!> See also: [[mfi_geqrf]], [[geqrf]].
pure subroutine zgeqrf(m,n,a,lda,tau,work,lwork,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(out) :: tau(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: lwork
    complex(REAL64), intent(inout) :: work(*)
end subroutine
end interface
end module

