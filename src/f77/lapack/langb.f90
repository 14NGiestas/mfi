module f77_lapack_langb
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANGB.
!> Supports s, d, c, z.
!> See also: [[mfi_langb]], [[slangb]], [[dlangb]], [[clangb]], [[zlangb]].
interface f77_langb
!> Original interface for SLANGB
!> See also: [[mfi_langb]], [[langb]].
!> SLANGB computes a norm of a general band matrix.
pure function slangb(norm, n, kl, ku, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: slangb
    character, intent(in) :: norm
    integer, intent(in) :: n, kl, ku, ldab
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANGB
!> See also: [[mfi_langb]], [[langb]].
!> DLANGB computes a norm of a general band matrix.
pure function dlangb(norm, n, kl, ku, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: dlangb
    character, intent(in) :: norm
    integer, intent(in) :: n, kl, ku, ldab
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANGB
!> See also: [[mfi_langb]], [[langb]].
!> CLANGB computes a norm of a general band matrix.
pure function clangb(norm, n, kl, ku, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: clangb
    character, intent(in) :: norm
    integer, intent(in) :: n, kl, ku, ldab
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANGB
!> See also: [[mfi_langb]], [[langb]].
!> ZLANGB computes a norm of a general band matrix.
pure function zlangb(norm, n, kl, ku, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: zlangb
    character, intent(in) :: norm
    integer, intent(in) :: n, kl, ku, ldab
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

