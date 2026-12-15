module mfi_lapack_gbtrs
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbtrs:sgbtrs]], [[f77_gbtrs:dgbtrs]], [[f77_gbtrs:cgbtrs]], [[f77_gbtrs:zgbtrs]].
interface mfi_gbtrs
    module procedure :: mfi_sgbtrs
    module procedure :: mfi_dgbtrs
    module procedure :: mfi_cgbtrs
    module procedure :: mfi_zgbtrs
end interface

contains

!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_sgbtrs(ab, ipiv, b, trans, kl, ku, info)
    real(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_dgbtrs(ab, ipiv, b, trans, kl, ku, info)
    real(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_cgbtrs(ab, ipiv, b, trans, kl, ku, info)
    complex(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_zgbtrs(ab, ipiv, b, trans, kl, ku, info)
    complex(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
end module

