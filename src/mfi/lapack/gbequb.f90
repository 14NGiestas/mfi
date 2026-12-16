module mfi_lapack_gbequb
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBEQUB.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbequb:sgbequb]], [[f77_gbequb:dgbequb]], [[f77_gbequb:cgbequb]], [[f77_gbequb:zgbequb]].
interface mfi_gbequb
    module procedure :: mfi_sgbequb
    module procedure :: mfi_dgbequb
    module procedure :: mfi_cgbequb
    module procedure :: mfi_zgbequb
end interface

contains

!> Modern interface for [[f77_gbequb:f77_gbequb]].
!> See also: [[mfi_gbequb]], [[f77_gbequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general band matrix stored with at least
!> `kl+ku+1` rows (`A(i,j)` at `ab(ku+1+i-j, j)`).
!>
!> `m` defaults to `size(r)`, `kl` to `(ldab-1)/2` and then `ku` to
!> `ldab-kl-1` (so a square symmetric band needs nothing extra).
!> `rowcnd`, `colcnd` and `amax` are optional diagnostics.
!> For this routine `r`/`c` are exact powers of the radix (no rounding
!> error is introduced), so scaled magnitudes lie in
!> [1/sqrt(radix), sqrt(radix)]; `amax` is the largest row scale (a radix
!> power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: zero row/column); MFI's
!> errors are `-1001` (invalid band parameters or short `r`/`c`).
pure subroutine mfi_sgbequb(ab, r, c, m, kl, ku, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: r(:)
    real(REAL32), intent(out) :: c(:)
    real(wp), intent(out), optional :: rowcnd
    real(wp) :: local_rowcnd
    real(wp), intent(out), optional :: colcnd
    real(wp) :: local_colcnd
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    local_m = size(r)
    if (present(m)) local_m = m
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    local_rowcnd = 1.0_wp
    local_colcnd = 1.0_wp
    local_amax = 0.0_wp
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. (n > 0 .and. size(ab,1) < local_kl+local_ku+1)) then
        local_info = -1001
    else if (size(r) < local_m .or. size(c) < n) then
        local_info = -1001
    else if (n == 0) then
        if (local_m > 0) r = 1.0_wp
        local_info = 0
    else
        call f77_gbequb(local_m, n, local_kl, local_ku, ab, ldab, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
    end if
    if (present(rowcnd)) rowcnd = local_rowcnd
    if (present(colcnd)) colcnd = local_colcnd
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbequb:f77_gbequb]].
!> See also: [[mfi_gbequb]], [[f77_gbequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general band matrix stored with at least
!> `kl+ku+1` rows (`A(i,j)` at `ab(ku+1+i-j, j)`).
!>
!> `m` defaults to `size(r)`, `kl` to `(ldab-1)/2` and then `ku` to
!> `ldab-kl-1` (so a square symmetric band needs nothing extra).
!> `rowcnd`, `colcnd` and `amax` are optional diagnostics.
!> For this routine `r`/`c` are exact powers of the radix (no rounding
!> error is introduced), so scaled magnitudes lie in
!> [1/sqrt(radix), sqrt(radix)]; `amax` is the largest row scale (a radix
!> power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: zero row/column); MFI's
!> errors are `-1001` (invalid band parameters or short `r`/`c`).
pure subroutine mfi_dgbequb(ab, r, c, m, kl, ku, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: r(:)
    real(REAL64), intent(out) :: c(:)
    real(wp), intent(out), optional :: rowcnd
    real(wp) :: local_rowcnd
    real(wp), intent(out), optional :: colcnd
    real(wp) :: local_colcnd
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    local_m = size(r)
    if (present(m)) local_m = m
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    local_rowcnd = 1.0_wp
    local_colcnd = 1.0_wp
    local_amax = 0.0_wp
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. (n > 0 .and. size(ab,1) < local_kl+local_ku+1)) then
        local_info = -1001
    else if (size(r) < local_m .or. size(c) < n) then
        local_info = -1001
    else if (n == 0) then
        if (local_m > 0) r = 1.0_wp
        local_info = 0
    else
        call f77_gbequb(local_m, n, local_kl, local_ku, ab, ldab, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
    end if
    if (present(rowcnd)) rowcnd = local_rowcnd
    if (present(colcnd)) colcnd = local_colcnd
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbequb:f77_gbequb]].
!> See also: [[mfi_gbequb]], [[f77_gbequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general band matrix stored with at least
!> `kl+ku+1` rows (`A(i,j)` at `ab(ku+1+i-j, j)`).
!>
!> `m` defaults to `size(r)`, `kl` to `(ldab-1)/2` and then `ku` to
!> `ldab-kl-1` (so a square symmetric band needs nothing extra).
!> `rowcnd`, `colcnd` and `amax` are optional diagnostics.
!> For this routine `r`/`c` are exact powers of the radix (no rounding
!> error is introduced), so scaled magnitudes lie in
!> [1/sqrt(radix), sqrt(radix)]; `amax` is the largest row scale (a radix
!> power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: zero row/column); MFI's
!> errors are `-1001` (invalid band parameters or short `r`/`c`).
pure subroutine mfi_cgbequb(ab, r, c, m, kl, ku, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(out) :: r(:)
    real(REAL32), intent(out) :: c(:)
    real(wp), intent(out), optional :: rowcnd
    real(wp) :: local_rowcnd
    real(wp), intent(out), optional :: colcnd
    real(wp) :: local_colcnd
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    local_m = size(r)
    if (present(m)) local_m = m
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    local_rowcnd = 1.0_wp
    local_colcnd = 1.0_wp
    local_amax = 0.0_wp
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. (n > 0 .and. size(ab,1) < local_kl+local_ku+1)) then
        local_info = -1001
    else if (size(r) < local_m .or. size(c) < n) then
        local_info = -1001
    else if (n == 0) then
        if (local_m > 0) r = 1.0_wp
        local_info = 0
    else
        call f77_gbequb(local_m, n, local_kl, local_ku, ab, ldab, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
    end if
    if (present(rowcnd)) rowcnd = local_rowcnd
    if (present(colcnd)) colcnd = local_colcnd
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbequb:f77_gbequb]].
!> See also: [[mfi_gbequb]], [[f77_gbequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general band matrix stored with at least
!> `kl+ku+1` rows (`A(i,j)` at `ab(ku+1+i-j, j)`).
!>
!> `m` defaults to `size(r)`, `kl` to `(ldab-1)/2` and then `ku` to
!> `ldab-kl-1` (so a square symmetric band needs nothing extra).
!> `rowcnd`, `colcnd` and `amax` are optional diagnostics.
!> For this routine `r`/`c` are exact powers of the radix (no rounding
!> error is introduced), so scaled magnitudes lie in
!> [1/sqrt(radix), sqrt(radix)]; `amax` is the largest row scale (a radix
!> power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: zero row/column); MFI's
!> errors are `-1001` (invalid band parameters or short `r`/`c`).
pure subroutine mfi_zgbequb(ab, r, c, m, kl, ku, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(out) :: r(:)
    real(REAL64), intent(out) :: c(:)
    real(wp), intent(out), optional :: rowcnd
    real(wp) :: local_rowcnd
    real(wp), intent(out), optional :: colcnd
    real(wp) :: local_colcnd
    real(wp), intent(out), optional :: amax
    real(wp) :: local_amax
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    local_m = size(r)
    if (present(m)) local_m = m
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    local_rowcnd = 1.0_wp
    local_colcnd = 1.0_wp
    local_amax = 0.0_wp
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. (n > 0 .and. size(ab,1) < local_kl+local_ku+1)) then
        local_info = -1001
    else if (size(r) < local_m .or. size(c) < n) then
        local_info = -1001
    else if (n == 0) then
        if (local_m > 0) r = 1.0_wp
        local_info = 0
    else
        call f77_gbequb(local_m, n, local_kl, local_ku, ab, ldab, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
    end if
    if (present(rowcnd)) rowcnd = local_rowcnd
    if (present(colcnd)) colcnd = local_colcnd
    if (present(amax)) amax = local_amax
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbequb', local_info)
    end if
end subroutine
end module

