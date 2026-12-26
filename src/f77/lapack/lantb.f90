module f77_lapack_lantb
    use iso_fortran_env
    implicit none

!> Generic old style interface for LANTB.
!> Supports s, d, c, z.
!> See also: [[mfi_lantb]], [[slantb]], [[dlantb]], [[clantb]], [[zlantb]].
interface f77_lantb
!> Original interface for SLANTB
!> See also: [[mfi_lantb]], [[lantb]].
!> SLANTB computes a norm of a triangular band matrix.
pure function slantb(norm, uplo, diag, n, k, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: slantb
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n, k, ldab
    real(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for DLANTB
!> See also: [[mfi_lantb]], [[lantb]].
!> DLANTB computes a norm of a triangular band matrix.
pure function dlantb(norm, uplo, diag, n, k, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: dlantb
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n, k, ldab
    real(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
!> Original interface for CLANTB
!> See also: [[mfi_lantb]], [[lantb]].
!> CLANTB computes a norm of a triangular band matrix.
pure function clantb(norm, uplo, diag, n, k, ab, ldab, work)
    import :: REAL32
    real(REAL32) :: clantb
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n, k, ldab
    complex(REAL32), intent(in) :: ab(ldab,*)
    real(REAL32), intent(in) :: work(*)
end function
!> Original interface for ZLANTB
!> See also: [[mfi_lantb]], [[lantb]].
!> ZLANTB computes a norm of a triangular band matrix.
pure function zlantb(norm, uplo, diag, n, k, ab, ldab, work)
    import :: REAL64
    real(REAL64) :: zlantb
    character, intent(in) :: norm, uplo, diag
    integer, intent(in) :: n, k, ldab
    complex(REAL64), intent(in) :: ab(ldab,*)
    real(REAL64), intent(in) :: work(*)
end function
end interface
end module

