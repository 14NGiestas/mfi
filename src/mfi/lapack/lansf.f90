module mfi_lapack_lansf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LANSF.
!> Supports s, d.
!> See also:
!> [[f77_lansf:slansf]], [[f77_lansf:dlansf]].
interface mfi_lansf
    module procedure :: mfi_slansf
    module procedure :: mfi_dlansf
end interface

contains

!> Modern interface for [[f77_lansf:f77_lansf]].
!> See also: [[mfi_lansf]], [[f77_lansf]].
!> Computes a norm of a symmetric (or Hermitian) matrix in RFP format `a`.
!>
!> `a` is an RFP matrix (length >= `n*(n+1)/2`); `n` defaults to the order
!> inferred from `size(a)`. `transr` (default `'N'`) selects the RFP storage
!> (`'N'`/`'T'` for real, `'N'`/`'C'` for complex). `uplo` (default `'U'`)
!> selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_slansf(a, transr, uplo, norm, n) result(res)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: n
    integer :: local_n
    real(REAL32) :: res
    integer :: l_n, nt
    real(REAL32) :: work(max(1,size(a)))
    nt = size(a)
    l_n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(nt, wp)))/2.0_wp)
    do while (l_n > 0 .and. int(l_n,int64)*(int(l_n,int64)+1_int64)/2_int64 > int(nt,int64))
        l_n = l_n - 1
    end do
    do while (int(l_n+1,int64)*(int(l_n+2,int64))/2_int64 <= int(nt,int64))
        l_n = l_n + 1
    end do
    if (present(n)) l_n = n
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('NnTt', local_transr) == 0) then
        error stop "mfi_slansf: invalid transr, expected 'N' or 'T'"
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_slansf: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_slansf: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (l_n < 0) then
        error stop "mfi_slansf: invalid n, expected >= 0"
    end if
    if (int(nt,int64) < int(l_n,int64)*(int(l_n,int64)+1_int64)/2_int64) then
        error stop "mfi_slansf: invalid a size, expected >= n*(n+1)/2"
    end if
    res = f77_lansf(local_norm, local_transr, local_uplo, l_n, a, work)
end function
!> Modern interface for [[f77_lansf:f77_lansf]].
!> See also: [[mfi_lansf]], [[f77_lansf]].
!> Computes a norm of a symmetric (or Hermitian) matrix in RFP format `a`.
!>
!> `a` is an RFP matrix (length >= `n*(n+1)/2`); `n` defaults to the order
!> inferred from `size(a)`. `transr` (default `'N'`) selects the RFP storage
!> (`'N'`/`'T'` for real, `'N'`/`'C'` for complex). `uplo` (default `'U'`)
!> selects the triangle.
!>
!> `norm` selects LAPACK's norm (upper case, as in LAPACK): `'1'` (default)
!> or `'O'` for the one-norm, `'I'` for the infinity-norm, `'F'` or `'E'`
!> for the Frobenius norm, `'M'` for the max-abs element.
!>
!> Invalid arguments are reported through an `error stop` (the function
!> cannot return an `info`).
pure function mfi_dlansf(a, transr, uplo, norm, n) result(res)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:)
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(in), optional :: n
    integer :: local_n
    real(REAL64) :: res
    integer :: l_n, nt
    real(REAL64) :: work(max(1,size(a)))
    nt = size(a)
    l_n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(nt, wp)))/2.0_wp)
    do while (l_n > 0 .and. int(l_n,int64)*(int(l_n,int64)+1_int64)/2_int64 > int(nt,int64))
        l_n = l_n - 1
    end do
    do while (int(l_n+1,int64)*(int(l_n+2,int64))/2_int64 <= int(nt,int64))
        l_n = l_n + 1
    end do
    if (present(n)) l_n = n
    if (present(transr)) then
        local_transr = transr
    else
        local_transr = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (index('NnTt', local_transr) == 0) then
        error stop "mfi_dlansf: invalid transr, expected 'N' or 'T'"
    end if
    if (index('UuLl', local_uplo) == 0) then
        error stop "mfi_dlansf: invalid uplo, expected 'U' or 'L'"
    end if
    if (index('1OoIiFfEeMm', local_norm) == 0) then
        error stop "mfi_dlansf: invalid norm, expected one of '1', 'O', 'I', 'F', 'E', 'M'"
    end if
    if (l_n < 0) then
        error stop "mfi_dlansf: invalid n, expected >= 0"
    end if
    if (int(nt,int64) < int(l_n,int64)*(int(l_n,int64)+1_int64)/2_int64) then
        error stop "mfi_dlansf: invalid a size, expected >= n*(n+1)/2"
    end if
    res = f77_lansf(local_norm, local_transr, local_uplo, l_n, a, work)
end function
end module

