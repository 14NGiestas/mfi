module mfi_lapack_gbtrf
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbtrf:sgbtrf]], [[f77_gbtrf:dgbtrf]], [[f77_gbtrf:cgbtrf]], [[f77_gbtrf:zgbtrf]].
interface mfi_gbtrf
    module procedure :: mfi_sgbtrf
    module procedure :: mfi_dgbtrf
    module procedure :: mfi_cgbtrf
    module procedure :: mfi_zgbtrf
end interface

contains

!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_sgbtrf(ab, ipiv, m, kl, ku, info)
    real(REAL32), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_dgbtrf(ab, ipiv, m, kl, ku, info)
    real(REAL64), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_cgbtrf(ab, ipiv, m, kl, ku, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_zgbtrf(ab, ipiv, m, kl, ku, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
end module

