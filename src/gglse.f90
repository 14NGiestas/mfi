module f77_lapack_gglse
    use iso_fortran_env
    implicit none

!> Generic old style interface for GGLSE.
!> Supports s, d, c, z.
!> See also: [[mfi_gglse]], [[sgglse]], [[dgglse]], [[cgglse]], [[zgglse]].
interface f77_gglse
!> Original interface for SGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine sgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(lda,*)
    real(REAL32), intent(inout) :: b(ldb,*)
    real(REAL32), intent(inout) :: c(*)
    real(REAL32), intent(inout) :: d(*)
    real(REAL32), intent(out) :: work(*)
    real(REAL32), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for DGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine dgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(lda,*)
    real(REAL64), intent(inout) :: b(ldb,*)
    real(REAL64), intent(inout) :: c(*)
    real(REAL64), intent(inout) :: d(*)
    real(REAL64), intent(out) :: work(*)
    real(REAL64), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for CGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine cgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL32
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(lda,*)
    complex(REAL32), intent(inout) :: b(ldb,*)
    complex(REAL32), intent(inout) :: c(*)
    complex(REAL32), intent(inout) :: d(*)
    complex(REAL32), intent(out) :: work(*)
    complex(REAL32), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
!> Original interface for ZGGLSE
!> See also: [[mfi_gglse]], [[gglse]].
pure subroutine zgglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, info)
    import :: REAL64
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(lda,*)
    complex(REAL64), intent(inout) :: b(ldb,*)
    complex(REAL64), intent(inout) :: c(*)
    complex(REAL64), intent(inout) :: d(*)
    complex(REAL64), intent(out) :: work(*)
    complex(REAL64), intent(out) :: x(*)
    integer, intent(out) :: info
    integer, intent(in) :: m
    integer, intent(in) :: n
    integer, intent(in) :: p
    integer, intent(in) :: lda
    integer, intent(in) :: ldb
    integer, intent(in) :: lwork
end subroutine
end interface
end module

