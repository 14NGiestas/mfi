module mfi_lapack_lascl
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for LASCL.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lascl:slascl]], [[f77_lascl:dlascl]], [[f77_lascl:clascl]], [[f77_lascl:zlascl]].
interface mfi_lascl
    module procedure :: mfi_slascl
    module procedure :: mfi_dlascl
    module procedure :: mfi_clascl
    module procedure :: mfi_zlascl
end interface

contains

!> Modern interface for [[f77_lascl:f77_lascl]].
!> See also: [[mfi_lascl]], [[f77_lascl]].
!> Multiplies the matrix `a` by `cto/cfrom` (or by `cfrom/cto` when
!> `mul='M'`), protecting against overflow: `type` (`'G'` default) selects
!> the storage - `'G'`eneral, `'L'`ower triangle, `'U'`pper triangle,
!> `'H'` upper Hessenberg, `'B'` lower band (`kl`), `'Q'` upper band (`ku`)
!> or `'Z'` band (`kl` and `ku`). `m` (optional) is the matrix order
!> (default `size(a,1)`, or `size(a,2)` for band storage).
!>
!> `info` follows the LAPACK convention (`< 0`: illegal argument);
!> MFI's own error is `-1001` (invalid selector).
pure subroutine mfi_slascl(a, cfrom, cto, type, kl, ku, mul, m, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: cfrom
    real(REAL32), intent(in) :: cto
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: type
    character :: local_type
    character, intent(in), optional :: mul
    character :: local_mul
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, lda, l_kl, l_ku
    n = size(a,2)
    lda = max(1,size(a,1))
    l_kl = 0
    if (present(kl)) l_kl = kl
    l_ku = 0
    if (present(ku)) l_ku = ku
    if (present(type)) then
        local_type = type
    else
        local_type = 'G'
    end if
    if (present(mul)) then
        local_mul = mul
    else
        local_mul = 'D'
    end if
    ! Band storage is (kl+1), (ku+1) or (kl+ku+1) rows of an order-m matrix
    l_m = size(a,1)
    if (index('BbQqZz', local_type) > 0) l_m = n
    if (present(m)) l_m = m
    if (index('GgLlUuHhBbQqZz', local_type) == 0 .or. index('DdMm', local_mul) == 0) then
        local_info = -1001
    else if (local_mul == 'M' .or. local_mul == 'm') then
        call f77_lascl(local_type, l_kl, l_ku, cto, cfrom, l_m, n, a, lda, local_info)
    else
        call f77_lascl(local_type, l_kl, l_ku, cfrom, cto, l_m, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lascl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lascl:f77_lascl]].
!> See also: [[mfi_lascl]], [[f77_lascl]].
!> Multiplies the matrix `a` by `cto/cfrom` (or by `cfrom/cto` when
!> `mul='M'`), protecting against overflow: `type` (`'G'` default) selects
!> the storage - `'G'`eneral, `'L'`ower triangle, `'U'`pper triangle,
!> `'H'` upper Hessenberg, `'B'` lower band (`kl`), `'Q'` upper band (`ku`)
!> or `'Z'` band (`kl` and `ku`). `m` (optional) is the matrix order
!> (default `size(a,1)`, or `size(a,2)` for band storage).
!>
!> `info` follows the LAPACK convention (`< 0`: illegal argument);
!> MFI's own error is `-1001` (invalid selector).
pure subroutine mfi_dlascl(a, cfrom, cto, type, kl, ku, mul, m, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: cfrom
    real(REAL64), intent(in) :: cto
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: type
    character :: local_type
    character, intent(in), optional :: mul
    character :: local_mul
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, lda, l_kl, l_ku
    n = size(a,2)
    lda = max(1,size(a,1))
    l_kl = 0
    if (present(kl)) l_kl = kl
    l_ku = 0
    if (present(ku)) l_ku = ku
    if (present(type)) then
        local_type = type
    else
        local_type = 'G'
    end if
    if (present(mul)) then
        local_mul = mul
    else
        local_mul = 'D'
    end if
    ! Band storage is (kl+1), (ku+1) or (kl+ku+1) rows of an order-m matrix
    l_m = size(a,1)
    if (index('BbQqZz', local_type) > 0) l_m = n
    if (present(m)) l_m = m
    if (index('GgLlUuHhBbQqZz', local_type) == 0 .or. index('DdMm', local_mul) == 0) then
        local_info = -1001
    else if (local_mul == 'M' .or. local_mul == 'm') then
        call f77_lascl(local_type, l_kl, l_ku, cto, cfrom, l_m, n, a, lda, local_info)
    else
        call f77_lascl(local_type, l_kl, l_ku, cfrom, cto, l_m, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lascl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lascl:f77_lascl]].
!> See also: [[mfi_lascl]], [[f77_lascl]].
!> Multiplies the matrix `a` by `cto/cfrom` (or by `cfrom/cto` when
!> `mul='M'`), protecting against overflow: `type` (`'G'` default) selects
!> the storage - `'G'`eneral, `'L'`ower triangle, `'U'`pper triangle,
!> `'H'` upper Hessenberg, `'B'` lower band (`kl`), `'Q'` upper band (`ku`)
!> or `'Z'` band (`kl` and `ku`). `m` (optional) is the matrix order
!> (default `size(a,1)`, or `size(a,2)` for band storage).
!>
!> `info` follows the LAPACK convention (`< 0`: illegal argument);
!> MFI's own error is `-1001` (invalid selector).
pure subroutine mfi_clascl(a, cfrom, cto, type, kl, ku, mul, m, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: cfrom
    real(REAL32), intent(in) :: cto
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: type
    character :: local_type
    character, intent(in), optional :: mul
    character :: local_mul
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, lda, l_kl, l_ku
    n = size(a,2)
    lda = max(1,size(a,1))
    l_kl = 0
    if (present(kl)) l_kl = kl
    l_ku = 0
    if (present(ku)) l_ku = ku
    if (present(type)) then
        local_type = type
    else
        local_type = 'G'
    end if
    if (present(mul)) then
        local_mul = mul
    else
        local_mul = 'D'
    end if
    ! Band storage is (kl+1), (ku+1) or (kl+ku+1) rows of an order-m matrix
    l_m = size(a,1)
    if (index('BbQqZz', local_type) > 0) l_m = n
    if (present(m)) l_m = m
    if (index('GgLlUuHhBbQqZz', local_type) == 0 .or. index('DdMm', local_mul) == 0) then
        local_info = -1001
    else if (local_mul == 'M' .or. local_mul == 'm') then
        call f77_lascl(local_type, l_kl, l_ku, cto, cfrom, l_m, n, a, lda, local_info)
    else
        call f77_lascl(local_type, l_kl, l_ku, cfrom, cto, l_m, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lascl', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lascl:f77_lascl]].
!> See also: [[mfi_lascl]], [[f77_lascl]].
!> Multiplies the matrix `a` by `cto/cfrom` (or by `cfrom/cto` when
!> `mul='M'`), protecting against overflow: `type` (`'G'` default) selects
!> the storage - `'G'`eneral, `'L'`ower triangle, `'U'`pper triangle,
!> `'H'` upper Hessenberg, `'B'` lower band (`kl`), `'Q'` upper band (`ku`)
!> or `'Z'` band (`kl` and `ku`). `m` (optional) is the matrix order
!> (default `size(a,1)`, or `size(a,2)` for band storage).
!>
!> `info` follows the LAPACK convention (`< 0`: illegal argument);
!> MFI's own error is `-1001` (invalid selector).
pure subroutine mfi_zlascl(a, cfrom, cto, type, kl, ku, mul, m, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: cfrom
    real(REAL64), intent(in) :: cto
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: type
    character :: local_type
    character, intent(in), optional :: mul
    character :: local_mul
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, lda, l_kl, l_ku
    n = size(a,2)
    lda = max(1,size(a,1))
    l_kl = 0
    if (present(kl)) l_kl = kl
    l_ku = 0
    if (present(ku)) l_ku = ku
    if (present(type)) then
        local_type = type
    else
        local_type = 'G'
    end if
    if (present(mul)) then
        local_mul = mul
    else
        local_mul = 'D'
    end if
    ! Band storage is (kl+1), (ku+1) or (kl+ku+1) rows of an order-m matrix
    l_m = size(a,1)
    if (index('BbQqZz', local_type) > 0) l_m = n
    if (present(m)) l_m = m
    if (index('GgLlUuHhBbQqZz', local_type) == 0 .or. index('DdMm', local_mul) == 0) then
        local_info = -1001
    else if (local_mul == 'M' .or. local_mul == 'm') then
        call f77_lascl(local_type, l_kl, l_ku, cto, cfrom, l_m, n, a, lda, local_info)
    else
        call f77_lascl(local_type, l_kl, l_ku, cfrom, cto, l_m, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_lascl', local_info)
    end if
end subroutine
end module

