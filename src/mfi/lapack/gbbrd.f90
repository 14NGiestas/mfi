module mfi_lapack_gbbrd
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GBBRD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbbrd:sgbbrd]], [[f77_gbbrd:dgbbrd]], [[f77_gbbrd:cgbbrd]], [[f77_gbbrd:zgbbrd]].
interface mfi_gbbrd
    module procedure :: mfi_sgbbrd
    module procedure :: mfi_dgbbrd
    module procedure :: mfi_cgbbrd
    module procedure :: mfi_zgbbrd
end interface

contains

!> Modern interface for [[f77_gbbrd:f77_gbbrd]].
!> See also: [[mfi_gbbrd]], [[f77_gbbrd]].
!> Reduces a general band matrix \( A \) (stored in `ab` with
!> `kl+ku+1` rows, `A(i,j)` at `ab(ku+1+i-j, j)`) to bidiagonal form
!> \( Q B P^T \) with real diagonal `d` and superdiagonal `e`, optionally
!> accumulating the orthogonal/unitary transformations in `q` (`m x m`)
!> and `pt` (`n x n`), and optionally applying them to the `m x ncc`
!> matrix `c` (inout; `ncc = size(c,2)`).
!>
!> `m` defaults to `n` (the number of columns of `ab`), `kl` to
!> `(ldab-1)/2` and then `ku` to `ldab-kl-1` (so a square symmetric band
!> needs nothing extra). Band storage cannot encode `m`, so pass `m`
!> whenever `A` is not square.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (negative `m`/`kl`/`ku`, too few band rows, short `d`/`e`, or `q`/`pt`/`c`
!> smaller than `m x m`/`n x n`/`m x ncc`).
pure subroutine mfi_sgbbrd(ab, d, e, m, kl, ku, c, q, pt, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    real(REAL32), intent(inout), optional, target :: c(:,:)
    real(REAL32), intent(out), optional, target :: q(:,:), pt(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, ldab, ldq, ldpt, ldc, ncc, allocation_status, deallocation_status
    real(REAL32), target :: l_c2(1,1), l_q2(1,1), l_pt2(1,1)
    real(REAL32), pointer :: local_c(:,:), local_q(:,:), local_pt(:,:), work(:)
    local_c => null()
    local_q => null()
    local_pt => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    if (present(m)) then
        local_m = m
    else
        local_m = n
    end if
    ldab = max(1,size(ab,1))
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. &
        size(ab,1) < local_kl+local_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < min(local_m,n) .or. size(e) < max(0,min(local_m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(c)) then
        if (size(c,1) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_c => c
        ldc = max(1,size(c,1))
        ncc = size(c,2)
    else
        local_c => l_c2
        ldc = 1
        ncc = 0
    end if
    if (present(q)) then
        if (size(q,1) < local_m .or. size(q,2) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        vect = 'Q'
    else
        local_q => l_q2
        ldq = 1
        vect = 'N'
    end if
    if (present(pt)) then
        if (size(pt,1) < n .or. size(pt,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_pt => pt
        ldpt = max(1,size(pt,1))
        if (vect == 'Q') then
            vect = 'B'
        else
            vect = 'P'
        end if
    else
        local_pt => l_pt2
        ldpt = 1
    end if
    allocate(work(max(1,2*max(local_m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbbrd(vect, local_m, n, ncc, local_kl, local_ku, ab, ldab, d, e, &
                          local_q, ldq, local_pt, ldpt, local_c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbbrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbbrd:f77_gbbrd]].
!> See also: [[mfi_gbbrd]], [[f77_gbbrd]].
!> Reduces a general band matrix \( A \) (stored in `ab` with
!> `kl+ku+1` rows, `A(i,j)` at `ab(ku+1+i-j, j)`) to bidiagonal form
!> \( Q B P^T \) with real diagonal `d` and superdiagonal `e`, optionally
!> accumulating the orthogonal/unitary transformations in `q` (`m x m`)
!> and `pt` (`n x n`), and optionally applying them to the `m x ncc`
!> matrix `c` (inout; `ncc = size(c,2)`).
!>
!> `m` defaults to `n` (the number of columns of `ab`), `kl` to
!> `(ldab-1)/2` and then `ku` to `ldab-kl-1` (so a square symmetric band
!> needs nothing extra). Band storage cannot encode `m`, so pass `m`
!> whenever `A` is not square.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (negative `m`/`kl`/`ku`, too few band rows, short `d`/`e`, or `q`/`pt`/`c`
!> smaller than `m x m`/`n x n`/`m x ncc`).
pure subroutine mfi_dgbbrd(ab, d, e, m, kl, ku, c, q, pt, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    real(REAL64), intent(inout), optional, target :: c(:,:)
    real(REAL64), intent(out), optional, target :: q(:,:), pt(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, ldab, ldq, ldpt, ldc, ncc, allocation_status, deallocation_status
    real(REAL64), target :: l_c2(1,1), l_q2(1,1), l_pt2(1,1)
    real(REAL64), pointer :: local_c(:,:), local_q(:,:), local_pt(:,:), work(:)
    local_c => null()
    local_q => null()
    local_pt => null()
    work => null()
    allocation_status = 0
    n = size(ab,2)
    if (present(m)) then
        local_m = m
    else
        local_m = n
    end if
    ldab = max(1,size(ab,1))
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. &
        size(ab,1) < local_kl+local_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < min(local_m,n) .or. size(e) < max(0,min(local_m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(c)) then
        if (size(c,1) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_c => c
        ldc = max(1,size(c,1))
        ncc = size(c,2)
    else
        local_c => l_c2
        ldc = 1
        ncc = 0
    end if
    if (present(q)) then
        if (size(q,1) < local_m .or. size(q,2) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        vect = 'Q'
    else
        local_q => l_q2
        ldq = 1
        vect = 'N'
    end if
    if (present(pt)) then
        if (size(pt,1) < n .or. size(pt,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_pt => pt
        ldpt = max(1,size(pt,1))
        if (vect == 'Q') then
            vect = 'B'
        else
            vect = 'P'
        end if
    else
        local_pt => l_pt2
        ldpt = 1
    end if
    allocate(work(max(1,2*max(local_m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gbbrd(vect, local_m, n, ncc, local_kl, local_ku, ab, ldab, d, e, &
                          local_q, ldq, local_pt, ldpt, local_c, ldc, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbbrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbbrd:f77_gbbrd]].
!> See also: [[mfi_gbbrd]], [[f77_gbbrd]].
!> Reduces a general band matrix \( A \) (stored in `ab` with
!> `kl+ku+1` rows, `A(i,j)` at `ab(ku+1+i-j, j)`) to bidiagonal form
!> \( Q B P^T \) with real diagonal `d` and superdiagonal `e`, optionally
!> accumulating the orthogonal/unitary transformations in `q` (`m x m`)
!> and `pt` (`n x n`), and optionally applying them to the `m x ncc`
!> matrix `c` (inout; `ncc = size(c,2)`).
!>
!> `m` defaults to `n` (the number of columns of `ab`), `kl` to
!> `(ldab-1)/2` and then `ku` to `ldab-kl-1` (so a square symmetric band
!> needs nothing extra). Band storage cannot encode `m`, so pass `m`
!> whenever `A` is not square.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (negative `m`/`kl`/`ku`, too few band rows, short `d`/`e`, or `q`/`pt`/`c`
!> smaller than `m x m`/`n x n`/`m x ncc`).
pure subroutine mfi_cgbbrd(ab, d, e, m, kl, ku, c, q, pt, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: d(:)
    real(REAL32), intent(out) :: e(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    complex(REAL32), intent(inout), optional, target :: c(:,:)
    complex(REAL32), intent(out), optional, target :: q(:,:), pt(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, ldab, ldq, ldpt, ldc, ncc, allocation_status, deallocation_status
    complex(REAL32), target :: l_c2(1,1), l_q2(1,1), l_pt2(1,1)
    complex(REAL32), pointer :: local_c(:,:), local_q(:,:), local_pt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_c => null()
    local_q => null()
    local_pt => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    if (present(m)) then
        local_m = m
    else
        local_m = n
    end if
    ldab = max(1,size(ab,1))
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. &
        size(ab,1) < local_kl+local_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < min(local_m,n) .or. size(e) < max(0,min(local_m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(c)) then
        if (size(c,1) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_c => c
        ldc = max(1,size(c,1))
        ncc = size(c,2)
    else
        local_c => l_c2
        ldc = 1
        ncc = 0
    end if
    if (present(q)) then
        if (size(q,1) < local_m .or. size(q,2) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        vect = 'Q'
    else
        local_q => l_q2
        ldq = 1
        vect = 'N'
    end if
    if (present(pt)) then
        if (size(pt,1) < n .or. size(pt,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_pt => pt
        ldpt = max(1,size(pt,1))
        if (vect == 'Q') then
            vect = 'B'
        else
            vect = 'P'
        end if
    else
        local_pt => l_pt2
        ldpt = 1
    end if
    allocate(work(max(1,2*max(local_m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,2*max(local_m,n))), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gbbrd(vect, local_m, n, ncc, local_kl, local_ku, ab, ldab, d, e, &
                          local_q, ldq, local_pt, ldpt, local_c, ldc, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbbrd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbbrd:f77_gbbrd]].
!> See also: [[mfi_gbbrd]], [[f77_gbbrd]].
!> Reduces a general band matrix \( A \) (stored in `ab` with
!> `kl+ku+1` rows, `A(i,j)` at `ab(ku+1+i-j, j)`) to bidiagonal form
!> \( Q B P^T \) with real diagonal `d` and superdiagonal `e`, optionally
!> accumulating the orthogonal/unitary transformations in `q` (`m x m`)
!> and `pt` (`n x n`), and optionally applying them to the `m x ncc`
!> matrix `c` (inout; `ncc = size(c,2)`).
!>
!> `m` defaults to `n` (the number of columns of `ab`), `kl` to
!> `(ldab-1)/2` and then `ku` to `ldab-kl-1` (so a square symmetric band
!> needs nothing extra). Band storage cannot encode `m`, so pass `m`
!> whenever `A` is not square.
!>
!> `info` follows the LAPACK convention (negative: invalid argument);
!> MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (negative `m`/`kl`/`ku`, too few band rows, short `d`/`e`, or `q`/`pt`/`c`
!> smaller than `m x m`/`n x n`/`m x ncc`).
pure subroutine mfi_zgbbrd(ab, d, e, m, kl, ku, c, q, pt, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: d(:)
    real(REAL64), intent(out) :: e(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    complex(REAL64), intent(inout), optional, target :: c(:,:)
    complex(REAL64), intent(out), optional, target :: q(:,:), pt(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: vect
    integer :: n, ldab, ldq, ldpt, ldc, ncc, allocation_status, deallocation_status
    complex(REAL64), target :: l_c2(1,1), l_q2(1,1), l_pt2(1,1)
    complex(REAL64), pointer :: local_c(:,:), local_q(:,:), local_pt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_c => null()
    local_q => null()
    local_pt => null()
    work => null()
    rwork => null()
    allocation_status = 0
    n = size(ab,2)
    if (present(m)) then
        local_m = m
    else
        local_m = n
    end if
    ldab = max(1,size(ab,1))
    local_kl = (ldab-1)/2
    if (present(kl)) local_kl = kl
    local_ku = ldab-local_kl-1
    if (present(ku)) local_ku = ku
    if (local_m < 0 .or. local_kl < 0 .or. local_ku < 0 .or. &
        size(ab,1) < local_kl+local_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (size(d) < min(local_m,n) .or. size(e) < max(0,min(local_m,n)-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(c)) then
        if (size(c,1) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_c => c
        ldc = max(1,size(c,1))
        ncc = size(c,2)
    else
        local_c => l_c2
        ldc = 1
        ncc = 0
    end if
    if (present(q)) then
        if (size(q,1) < local_m .or. size(q,2) < local_m) then
            local_info = -1001
            goto 404
        end if
        local_q => q
        ldq = max(1,size(q,1))
        vect = 'Q'
    else
        local_q => l_q2
        ldq = 1
        vect = 'N'
    end if
    if (present(pt)) then
        if (size(pt,1) < n .or. size(pt,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_pt => pt
        ldpt = max(1,size(pt,1))
        if (vect == 'Q') then
            vect = 'B'
        else
            vect = 'P'
        end if
    else
        local_pt => l_pt2
        ldpt = 1
    end if
    allocate(work(max(1,2*max(local_m,n))), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,2*max(local_m,n))), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gbbrd(vect, local_m, n, ncc, local_kl, local_ku, ab, ldab, d, e, &
                          local_q, ldq, local_pt, ldpt, local_c, ldc, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbbrd', local_info)
    end if
end subroutine
end module

