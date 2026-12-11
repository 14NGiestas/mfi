module mfi_lapack_geev
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GEEV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geev:sgeev]], [[f77_geev:dgeev]], [[f77_geev:cgeev]], [[f77_geev:zgeev]].
interface mfi_geev
    module procedure :: mfi_sgeev
    module procedure :: mfi_dgeev
    module procedure :: mfi_cgeev
    module procedure :: mfi_zgeev
end interface

contains

!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgeev(a, wr, wi, vl, vr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: wr(:)
    real(REAL32), intent(out) :: wi(:)
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgeev(a, wr, wi, vl, vr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: wr(:)
    real(REAL64), intent(out) :: wi(:)
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgeev(a, w, vl, vr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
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
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgeev(a, w, vl, vr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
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
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
end module

