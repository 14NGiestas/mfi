module mfi_lapack_gbsv
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbsv:sgbsv]], [[f77_gbsv:dgbsv]], [[f77_gbsv:cgbsv]], [[f77_gbsv:zgbsv]].
interface mfi_gbsv
    module procedure :: mfi_sgbsv
    module procedure :: mfi_dgbsv
    module procedure :: mfi_cgbsv
    module procedure :: mfi_zgbsv
end interface

contains

!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional, follows `kl`/`ku` so `b` can
!> always be passed positionally, and receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_sgbsv(ab, b, kl, ku, ipiv, info)
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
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
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional, follows `kl`/`ku` so `b` can
!> always be passed positionally, and receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_dgbsv(ab, b, kl, ku, ipiv, info)
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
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
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional, follows `kl`/`ku` so `b` can
!> always be passed positionally, and receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_cgbsv(ab, b, kl, ku, ipiv, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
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
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional, follows `kl`/`ku` so `b` can
!> always be passed positionally, and receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_zgbsv(ab, b, kl, ku, ipiv, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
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
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
end module

