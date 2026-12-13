module f77_lapack_gerq2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GERQ2.
!> Supports s, d, c, z.
!> See also: [[mfi_gerq2]], [[sgerq2]], [[dgerq2]], [[cgerq2]], [[zgerq2]].
interface f77_gerq2
!> Original interface for SGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine sgerq2(m,n,a,lda,tau,work,info)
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
!> Original interface for DGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine dgerq2(m,n,a,lda,tau,work,info)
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
!> Original interface for CGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine cgerq2(m,n,a,lda,tau,work,info)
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
!> Original interface for ZGERQ2
!> See also: [[mfi_gerq2]], [[gerq2]].
pure subroutine zgerq2(m,n,a,lda,tau,work,info)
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

