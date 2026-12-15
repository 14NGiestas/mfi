module f77_lapack_geql2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GEQL2.
!> Supports s, d, c, z.
!> See also: [[mfi_geql2]], [[sgeql2]], [[dgeql2]], [[cgeql2]], [[zgeql2]].
interface f77_geql2
!> Original interface for SGEQL2
!> See also: [[mfi_geql2]], [[geql2]].
pure subroutine sgeql2(m,n,a,lda,tau,work,info)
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
!> Original interface for DGEQL2
!> See also: [[mfi_geql2]], [[geql2]].
pure subroutine dgeql2(m,n,a,lda,tau,work,info)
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
!> Original interface for CGEQL2
!> See also: [[mfi_geql2]], [[geql2]].
pure subroutine cgeql2(m,n,a,lda,tau,work,info)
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
!> Original interface for ZGEQL2
!> See also: [[mfi_geql2]], [[geql2]].
pure subroutine zgeql2(m,n,a,lda,tau,work,info)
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

