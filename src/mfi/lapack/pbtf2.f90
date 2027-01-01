module mfi_lapack_pbtf2
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for PBTF2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbtf2:spbtf2]], [[f77_pbtf2:dpbtf2]], [[f77_pbtf2:cpbtf2]], [[f77_pbtf2:zpbtf2]].
interface mfi_pbtf2
    module procedure :: mfi_spbtf2
    module procedure :: mfi_dpbtf2
    module procedure :: mfi_cpbtf2
    module procedure :: mfi_zpbtf2
end interface

contains

!> Modern interface for [[f77_pbtf2:f77_pbtf2]].
!> See also: [[mfi_pbtf2]], [[f77_pbtf2]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix (unblocked algorithm).
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_spbtf2(ab, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtf2(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtf2:f77_pbtf2]].
!> See also: [[mfi_pbtf2]], [[f77_pbtf2]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix (unblocked algorithm).
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_dpbtf2(ab, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtf2(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtf2:f77_pbtf2]].
!> See also: [[mfi_pbtf2]], [[f77_pbtf2]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix (unblocked algorithm).
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_cpbtf2(ab, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtf2(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtf2:f77_pbtf2]].
!> See also: [[mfi_pbtf2]], [[f77_pbtf2]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix (unblocked algorithm).
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_zpbtf2(ab, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtf2(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtf2', local_info)
    end if
end subroutine
end module

