module mfi_lapack_sfrk
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for SFRK.
!> Supports s, d.
!> See also:
!> [[f77_sfrk:ssfrk]], [[f77_sfrk:dsfrk]].
interface mfi_sfrk
    module procedure :: mfi_ssfrk
    module procedure :: mfi_dsfrk
end interface

contains

!> Modern interface for [[f77_sfrk:f77_sfrk]].
!> See also: [[mfi_sfrk]], [[f77_sfrk]].
!> Performs the symmetric rank-k update
!> \( C := \alpha A A^T + \beta C \) (`trans='N'`) or
!> \( C := \alpha A^T A + \beta C \) (`trans='T'`), with `c` in
!> rectangular full packed (RFP) storage (`n(n+1)/2` elements; `n` is
!> derived from `size(c)`) and `a` (`n x k` for `'N'`, `k x n` otherwise).
!>
!> `alpha`/`beta` are real (also for complex types, as in LAPACK) and
!> default to `1`. `transr` (default `'N'`) selects the RFP storage
!> (`'T'` for real types, `'C'` for complex ones, when transposed),
!> `uplo` (default `'U'`) the triangle and `trans` (default `'N'`) the
!> form of the product.
!>
!> `info` is an MFI extension (LAPACK has none here): `0` on success and
!> `-1001` for an invalid wrapper argument.
pure subroutine mfi_ssfrk(a, c, alpha, beta, transr, uplo, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: c(:)
    real(wp), intent(in), optional :: alpha
    real(wp) :: local_alpha
    real(wp), intent(in), optional :: beta
    real(wp) :: local_beta
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, k, lda, cn
    cn = size(c)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(cn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(cn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(cn,int64))
        n = n + 1
    end do
    lda = max(1,size(a,1))
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = 1.0_wp
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = 1.0_wp
    end if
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('NnTt', local_trans) == 0 .or. &
        index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (index('Nn', local_trans) > 0) then
        if (size(a,1) < n) then
            local_info = -1001
        else if (n == 0) then
            local_info = 0
        else
            k = size(a,2)
            call f77_sfrk(local_transr, local_uplo, local_trans, n, k, local_alpha, a, lda, &
                              local_beta, c)
            local_info = 0
        end if
    else
        k = size(a,1)
        if (size(a,2) < n) then
            local_info = -1001
        else if (n == 0) then
            local_info = 0
        else
            call f77_sfrk(local_transr, local_uplo, local_trans, n, k, local_alpha, a, lda, &
                              local_beta, c)
            local_info = 0
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sfrk', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sfrk:f77_sfrk]].
!> See also: [[mfi_sfrk]], [[f77_sfrk]].
!> Performs the symmetric rank-k update
!> \( C := \alpha A A^T + \beta C \) (`trans='N'`) or
!> \( C := \alpha A^T A + \beta C \) (`trans='T'`), with `c` in
!> rectangular full packed (RFP) storage (`n(n+1)/2` elements; `n` is
!> derived from `size(c)`) and `a` (`n x k` for `'N'`, `k x n` otherwise).
!>
!> `alpha`/`beta` are real (also for complex types, as in LAPACK) and
!> default to `1`. `transr` (default `'N'`) selects the RFP storage
!> (`'T'` for real types, `'C'` for complex ones, when transposed),
!> `uplo` (default `'U'`) the triangle and `trans` (default `'N'`) the
!> form of the product.
!>
!> `info` is an MFI extension (LAPACK has none here): `0` on success and
!> `-1001` for an invalid wrapper argument.
pure subroutine mfi_dsfrk(a, c, alpha, beta, transr, uplo, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: c(:)
    real(wp), intent(in), optional :: alpha
    real(wp) :: local_alpha
    real(wp), intent(in), optional :: beta
    real(wp) :: local_beta
    character, intent(in), optional :: transr
    character :: local_transr
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, k, lda, cn
    cn = size(c)
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(cn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(cn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(cn,int64))
        n = n + 1
    end do
    lda = max(1,size(a,1))
    if (present(alpha)) then
        local_alpha = alpha
    else
        local_alpha = 1.0_wp
    end if
    if (present(beta)) then
        local_beta = beta
    else
        local_beta = 1.0_wp
    end if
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
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (index('NnTt', local_transr) == 0 .or. index('NnTt', local_trans) == 0 .or. &
        index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (index('Nn', local_trans) > 0) then
        if (size(a,1) < n) then
            local_info = -1001
        else if (n == 0) then
            local_info = 0
        else
            k = size(a,2)
            call f77_sfrk(local_transr, local_uplo, local_trans, n, k, local_alpha, a, lda, &
                              local_beta, c)
            local_info = 0
        end if
    else
        k = size(a,1)
        if (size(a,2) < n) then
            local_info = -1001
        else if (n == 0) then
            local_info = 0
        else
            call f77_sfrk(local_transr, local_uplo, local_trans, n, k, local_alpha, a, lda, &
                              local_beta, c)
            local_info = 0
        end if
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sfrk', local_info)
    end if
end subroutine
end module

