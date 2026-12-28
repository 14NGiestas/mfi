module f77_lapack_lange
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANGE.
!> Supports s, d, c, z.
!> See also: [[mfi_lange]], [[slange]], [[dlange]], [[clange]], [[zlange]].
interface f77_lange
!> Original interface for SLANGE
!> See also: [[mfi_lange]], [[lange]].
!> SLANGE computes a norm of a general matrix.
pure function slange(norm, m, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: slange
    character, intent(in) :: norm
    integer, intent(in) :: m, n, lda
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANGE
!> See also: [[mfi_lange]], [[lange]].
!> DLANGE computes a norm of a general matrix.
pure function dlange(norm, m, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: dlange
    character, intent(in) :: norm
    integer, intent(in) :: m, n, lda
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANGE
!> See also: [[mfi_lange]], [[lange]].
!> CLANGE computes a norm of a general matrix.
pure function clange(norm, m, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: clange
    character, intent(in) :: norm
    integer, intent(in) :: m, n, lda
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANGE
!> See also: [[mfi_lange]], [[lange]].
!> ZLANGE computes a norm of a general matrix.
pure function zlange(norm, m, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: zlange
    character, intent(in) :: norm
    integer, intent(in) :: m, n, lda
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

