module f77_lapack_lanhs
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANHS.
!> Supports s, d, c, z.
!> See also: [[mfi_lanhs]], [[slanhs]], [[dlanhs]], [[clanhs]], [[zlanhs]].
interface f77_lanhs
!> Original interface for SLANHS
!> See also: [[mfi_lanhs]], [[lanhs]].
!> SLANHS computes a norm of an upper Hessenberg matrix.
pure function slanhs(norm, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: slanhs
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    real(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANHS
!> See also: [[mfi_lanhs]], [[lanhs]].
!> DLANHS computes a norm of an upper Hessenberg matrix.
pure function dlanhs(norm, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: dlanhs
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    real(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANHS
!> See also: [[mfi_lanhs]], [[lanhs]].
!> CLANHS computes a norm of an upper Hessenberg matrix.
pure function clanhs(norm, n, a, lda, work)
    import :: REAL32
    real(REAL32) :: clanhs
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    complex(REAL32), intent(in) :: a(lda,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANHS
!> See also: [[mfi_lanhs]], [[lanhs]].
!> ZLANHS computes a norm of an upper Hessenberg matrix.
pure function zlanhs(norm, n, a, lda, work)
    import :: REAL64
    real(REAL64) :: zlanhs
    character, intent(in) :: norm
    integer, intent(in) :: n, lda
    complex(REAL64), intent(in) :: a(lda,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

