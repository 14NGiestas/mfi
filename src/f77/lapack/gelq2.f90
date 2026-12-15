module f77_lapack_gelq2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GELQ2.
!> Supports s, d, c, z.
!> See also: [[mfi_gelq2]], [[sgelq2]], [[dgelq2]], [[cgelq2]], [[zgelq2]].
interface f77_gelq2
!> Original interface for SGELQ2
!> See also: [[mfi_gelq2]], [[gelq2]].
pure subroutine sgelq2(m,n,a,lda,tau,work,info)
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
!> Original interface for DGELQ2
!> See also: [[mfi_gelq2]], [[gelq2]].
pure subroutine dgelq2(m,n,a,lda,tau,work,info)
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
!> Original interface for CGELQ2
!> See also: [[mfi_gelq2]], [[gelq2]].
pure subroutine cgelq2(m,n,a,lda,tau,work,info)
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
!> Original interface for ZGELQ2
!> See also: [[mfi_gelq2]], [[gelq2]].
pure subroutine zgelq2(m,n,a,lda,tau,work,info)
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

