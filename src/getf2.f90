module f77_lapack_getf2
    use iso_fortran_env
    implicit none

!> Generic old style interface for GETF2.
!> Supports s, d, c, z.
!> See also: [[mfi_getf2]], [[sgetf2]], [[dgetf2]], [[cgetf2]], [[zgetf2]].
interface f77_getf2
!> Original interface for SGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine sgetf2(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for DGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine dgetf2(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for CGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine cgetf2(m,n,a,lda,ipiv,info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
!> Original interface for ZGETF2
!> See also: [[mfi_getf2]], [[getf2]].
pure subroutine zgetf2(m,n,a,lda,ipiv,info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(out) :: ipiv(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: lda
end subroutine
end interface
end module

