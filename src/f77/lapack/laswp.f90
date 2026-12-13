module f77_lapack_laswp
    use iso_fortran_env
    implicit none

!> Generic old style interface for LASWP.
!> Supports s, d, c, z.
!> See also: [[mfi_laswp]], [[slaswp]], [[dlaswp]], [[claswp]], [[zlaswp]].
interface f77_laswp
!> Original interface for SLASWP
!> See also: [[mfi_laswp]], [[laswp]].
!> SLASWP applies a sequence of row interchanges to a matrix.
pure subroutine slaswp(n, a, lda, k1, k2, ipiv, incx)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in) :: incx
end subroutine
!> Original interface for DLASWP
!> See also: [[mfi_laswp]], [[laswp]].
!> DLASWP applies a sequence of row interchanges to a matrix.
pure subroutine dlaswp(n, a, lda, k1, k2, ipiv, incx)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in) :: incx
end subroutine
!> Original interface for CLASWP
!> See also: [[mfi_laswp]], [[laswp]].
!> CLASWP applies a sequence of row interchanges to a matrix.
pure subroutine claswp(n, a, lda, k1, k2, ipiv, incx)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in) :: incx
end subroutine
!> Original interface for ZLASWP
!> See also: [[mfi_laswp]], [[laswp]].
!> ZLASWP applies a sequence of row interchanges to a matrix.
pure subroutine zlaswp(n, a, lda, k1, k2, ipiv, incx)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    integer, intent(in) :: ipiv(*)
    integer, intent(in) :: n
    integer, intent(in) :: lda
    integer, intent(in) :: k1
    integer, intent(in) :: k2
    integer, intent(in) :: incx
end subroutine
end interface
end module

