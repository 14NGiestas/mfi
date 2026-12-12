module mfi_lapack_geequb
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEEQUB.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geequb:sgeequb]], [[f77_geequb:dgeequb]], [[f77_geequb:cgeequb]], [[f77_geequb:zgeequb]].
interface mfi_geequb
    module procedure :: mfi_sgeequb
    module procedure :: mfi_dgeequb
    module procedure :: mfi_cgeequb
    module procedure :: mfi_zgeequb
end interface

contains

!> Modern interface for [[f77_geequb:f77_geequb]].
!> See also: [[mfi_geequb]], [[f77_geequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general matrix: \( A(i,j) \) is scaled by
!> \( 1/(r(i) c(j)) \). `rowcnd`, `colcnd` and `amax` (optional) report the
!> ratio of the smallest to largest row/column scale and the largest
!> element magnitude.
!>
!> `r`/`c` are exact powers of the radix (no rounding error is introduced),
!> so scaled magnitudes lie in [1/sqrt(radix), sqrt(radix)]; `amax` is the
!> largest row scale (a radix power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: row `info` of `a` is zero
!> if `info <= m`, column `info-m` otherwise); MFI's own error is `-1001`
!> (short `r`/`c`).
pure subroutine mfi_sgeequb(a, r, c, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: r(:)
    real(REAL32), intent(out) :: c(:)
    real(REAL32), intent(out), optional :: rowcnd
    real(REAL32) :: local_rowcnd
    real(REAL32), intent(out), optional :: colcnd
    real(REAL32) :: local_colcnd
    real(REAL32), intent(out), optional :: amax
    real(REAL32) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (size(r) < m .or. size(c) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        if (m > 0) r = 1.0_wp
        if (n > 0) c = 1.0_wp
        if (present(rowcnd)) rowcnd = 1.0_wp
        if (present(colcnd)) colcnd = 1.0_wp
        if (present(amax)) amax = 0.0_wp
        local_info = 0
    else
        ! LAPACK may return before setting these (zero row/column)
        local_rowcnd = 1.0_wp
        local_colcnd = 1.0_wp
        local_amax = 0.0_wp
        call f77_geequb(m, n, a, lda, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
        if (present(rowcnd)) rowcnd = local_rowcnd
        if (present(colcnd)) colcnd = local_colcnd
        if (present(amax)) amax = local_amax
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geequb:f77_geequb]].
!> See also: [[mfi_geequb]], [[f77_geequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general matrix: \( A(i,j) \) is scaled by
!> \( 1/(r(i) c(j)) \). `rowcnd`, `colcnd` and `amax` (optional) report the
!> ratio of the smallest to largest row/column scale and the largest
!> element magnitude.
!>
!> `r`/`c` are exact powers of the radix (no rounding error is introduced),
!> so scaled magnitudes lie in [1/sqrt(radix), sqrt(radix)]; `amax` is the
!> largest row scale (a radix power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: row `info` of `a` is zero
!> if `info <= m`, column `info-m` otherwise); MFI's own error is `-1001`
!> (short `r`/`c`).
pure subroutine mfi_dgeequb(a, r, c, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: r(:)
    real(REAL64), intent(out) :: c(:)
    real(REAL64), intent(out), optional :: rowcnd
    real(REAL64) :: local_rowcnd
    real(REAL64), intent(out), optional :: colcnd
    real(REAL64) :: local_colcnd
    real(REAL64), intent(out), optional :: amax
    real(REAL64) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (size(r) < m .or. size(c) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        if (m > 0) r = 1.0_wp
        if (n > 0) c = 1.0_wp
        if (present(rowcnd)) rowcnd = 1.0_wp
        if (present(colcnd)) colcnd = 1.0_wp
        if (present(amax)) amax = 0.0_wp
        local_info = 0
    else
        ! LAPACK may return before setting these (zero row/column)
        local_rowcnd = 1.0_wp
        local_colcnd = 1.0_wp
        local_amax = 0.0_wp
        call f77_geequb(m, n, a, lda, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
        if (present(rowcnd)) rowcnd = local_rowcnd
        if (present(colcnd)) colcnd = local_colcnd
        if (present(amax)) amax = local_amax
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geequb:f77_geequb]].
!> See also: [[mfi_geequb]], [[f77_geequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general matrix: \( A(i,j) \) is scaled by
!> \( 1/(r(i) c(j)) \). `rowcnd`, `colcnd` and `amax` (optional) report the
!> ratio of the smallest to largest row/column scale and the largest
!> element magnitude.
!>
!> `r`/`c` are exact powers of the radix (no rounding error is introduced),
!> so scaled magnitudes lie in [1/sqrt(radix), sqrt(radix)]; `amax` is the
!> largest row scale (a radix power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: row `info` of `a` is zero
!> if `info <= m`, column `info-m` otherwise); MFI's own error is `-1001`
!> (short `r`/`c`).
pure subroutine mfi_cgeequb(a, r, c, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: r(:)
    real(REAL32), intent(out) :: c(:)
    real(REAL32), intent(out), optional :: rowcnd
    real(REAL32) :: local_rowcnd
    real(REAL32), intent(out), optional :: colcnd
    real(REAL32) :: local_colcnd
    real(REAL32), intent(out), optional :: amax
    real(REAL32) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (size(r) < m .or. size(c) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        if (m > 0) r = 1.0_wp
        if (n > 0) c = 1.0_wp
        if (present(rowcnd)) rowcnd = 1.0_wp
        if (present(colcnd)) colcnd = 1.0_wp
        if (present(amax)) amax = 0.0_wp
        local_info = 0
    else
        ! LAPACK may return before setting these (zero row/column)
        local_rowcnd = 1.0_wp
        local_colcnd = 1.0_wp
        local_amax = 0.0_wp
        call f77_geequb(m, n, a, lda, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
        if (present(rowcnd)) rowcnd = local_rowcnd
        if (present(colcnd)) colcnd = local_colcnd
        if (present(amax)) amax = local_amax
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geequb', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geequb:f77_geequb]].
!> See also: [[mfi_geequb]], [[f77_geequb]].
!> Computes row (`r`, length `m`) and column (`c`, length `n`) scaling
!> factors to equilibrate a general matrix: \( A(i,j) \) is scaled by
!> \( 1/(r(i) c(j)) \). `rowcnd`, `colcnd` and `amax` (optional) report the
!> ratio of the smallest to largest row/column scale and the largest
!> element magnitude.
!>
!> `r`/`c` are exact powers of the radix (no rounding error is introduced),
!> so scaled magnitudes lie in [1/sqrt(radix), sqrt(radix)]; `amax` is the
!> largest row scale (a radix power), not the largest element magnitude.
!>
!> `info` follows the LAPACK convention (`> 0`: row `info` of `a` is zero
!> if `info <= m`, column `info-m` otherwise); MFI's own error is `-1001`
!> (short `r`/`c`).
pure subroutine mfi_zgeequb(a, r, c, rowcnd, colcnd, amax, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: r(:)
    real(REAL64), intent(out) :: c(:)
    real(REAL64), intent(out), optional :: rowcnd
    real(REAL64) :: local_rowcnd
    real(REAL64), intent(out), optional :: colcnd
    real(REAL64) :: local_colcnd
    real(REAL64), intent(out), optional :: amax
    real(REAL64) :: local_amax
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    m = size(a,1)
    n = size(a,2)
    lda = max(1,m)
    if (size(r) < m .or. size(c) < n) then
        local_info = -1001
    else if (m == 0 .or. n == 0) then
        if (m > 0) r = 1.0_wp
        if (n > 0) c = 1.0_wp
        if (present(rowcnd)) rowcnd = 1.0_wp
        if (present(colcnd)) colcnd = 1.0_wp
        if (present(amax)) amax = 0.0_wp
        local_info = 0
    else
        ! LAPACK may return before setting these (zero row/column)
        local_rowcnd = 1.0_wp
        local_colcnd = 1.0_wp
        local_amax = 0.0_wp
        call f77_geequb(m, n, a, lda, r, c, local_rowcnd, local_colcnd, local_amax, local_info)
        if (present(rowcnd)) rowcnd = local_rowcnd
        if (present(colcnd)) colcnd = local_colcnd
        if (present(amax)) amax = local_amax
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geequb', local_info)
    end if
end subroutine
end module

