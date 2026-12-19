module mfi_lapack_ggevx
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

!> Generic modern interface for GGEVX.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggevx:sggevx]], [[f77_ggevx:dggevx]], [[f77_ggevx:cggevx]], [[f77_ggevx:zggevx]].
interface mfi_ggevx
    module procedure :: mfi_sggevx
    module procedure :: mfi_dggevx
    module procedure :: mfi_cggevx
    module procedure :: mfi_zggevx
end interface

contains

!> Modern interface for [[f77_ggevx:f77_ggevx]].
!> See also: [[mfi_ggevx]], [[f77_ggevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \), together with the
!> balancing and reciprocal condition numbers. Like `mfi_ggev`, real types
!> return the eigenvalues as \( (alphar(j) + i\,alphai(j)) / beta(j) \) via
!> `alphar`/`alphai`/`beta` and pack the eigenvectors of a conjugate pair in
!> two consecutive columns; complex types return `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` eigenvectors, `'B'` both.
!>
!> `lscale`/`rscale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm`/`bbnrm` are the norms of
!> the balanced matrix pair. `rconde`/`rcondv` are set to zero when the
!> selected `sense` does not compute them.
!>
!> `A` and `B` are overwritten; `vl`/`vr`, when present, must be at least
!> `n x n`. `info` follows the LAPACK convention (negative: invalid
!> argument, `n+1`/`n+2`: the QZ iteration or the eigenvector computation
!> failed); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_sggevx(a, b, alphar, alphai, beta, balanc, sense, vl, vr, lscale, rscale, &
                             abnrm, bbnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: alphar(:)
    real(REAL32), intent(out) :: alphai(:)
    real(REAL32), intent(out) :: beta(:)
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL32), intent(out), optional :: lscale(:), rscale(:), rconde(:), rcondv(:), abnrm, bbnrm
    integer,     intent(out), optional :: ilo, ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: called
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: local_lscale(:), local_rscale(:), local_rconde(:), local_rcondv(:)
    real(REAL32) :: local_abnrm, local_bbnrm
    integer :: local_ilo, local_ihi
    integer, pointer :: iwork(:)
    logical, pointer :: local_bwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    local_lscale => null()
    local_rscale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    local_bwork => null()
    allocation_status = 0
    called = .false.
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    local_bbnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(lscale)) then
        if (size(lscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rscale)) then
        if (size(rscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_lscale(max(1,n)), local_rscale(max(1,n)), &
             local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             local_bwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_lscale = 0.0_wp
    local_rscale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,n+6)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                      local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                      local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                      s_work, lwork, iwork, local_bwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                          local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                          local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                          work, lwork, iwork, local_bwork, local_info)
        called = .true.
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (called) then
        if (present(lscale)) lscale(1:n) = local_lscale(1:n)
        if (present(rscale)) rscale(1:n) = local_rscale(1:n)
        if (present(rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv)) rcondv(1:n) = local_rcondv(1:n)
        if (present(abnrm)) abnrm = local_abnrm
        if (present(bbnrm)) bbnrm = local_bbnrm
        if (present(ilo)) ilo = local_ilo
        if (present(ihi)) ihi = local_ihi
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_lscale)) deallocate(local_lscale, stat=deallocation_status)
    if (associated(local_rscale)) deallocate(local_rscale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_bwork)) deallocate(local_bwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggevx:f77_ggevx]].
!> See also: [[mfi_ggevx]], [[f77_ggevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \), together with the
!> balancing and reciprocal condition numbers. Like `mfi_ggev`, real types
!> return the eigenvalues as \( (alphar(j) + i\,alphai(j)) / beta(j) \) via
!> `alphar`/`alphai`/`beta` and pack the eigenvectors of a conjugate pair in
!> two consecutive columns; complex types return `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` eigenvectors, `'B'` both.
!>
!> `lscale`/`rscale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm`/`bbnrm` are the norms of
!> the balanced matrix pair. `rconde`/`rcondv` are set to zero when the
!> selected `sense` does not compute them.
!>
!> `A` and `B` are overwritten; `vl`/`vr`, when present, must be at least
!> `n x n`. `info` follows the LAPACK convention (negative: invalid
!> argument, `n+1`/`n+2`: the QZ iteration or the eigenvector computation
!> failed); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_dggevx(a, b, alphar, alphai, beta, balanc, sense, vl, vr, lscale, rscale, &
                             abnrm, bbnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: alphar(:)
    real(REAL64), intent(out) :: alphai(:)
    real(REAL64), intent(out) :: beta(:)
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL64), intent(out), optional :: lscale(:), rscale(:), rconde(:), rcondv(:), abnrm, bbnrm
    integer,     intent(out), optional :: ilo, ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: called
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: local_lscale(:), local_rscale(:), local_rconde(:), local_rcondv(:)
    real(REAL64) :: local_abnrm, local_bbnrm
    integer :: local_ilo, local_ihi
    integer, pointer :: iwork(:)
    logical, pointer :: local_bwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    local_lscale => null()
    local_rscale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    local_bwork => null()
    allocation_status = 0
    called = .false.
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    local_bbnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(lscale)) then
        if (size(lscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rscale)) then
        if (size(rscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_lscale(max(1,n)), local_rscale(max(1,n)), &
             local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             local_bwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_lscale = 0.0_wp
    local_rscale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,n+6)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                      local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                      local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                      s_work, lwork, iwork, local_bwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alphar, alphai, beta, &
                          local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                          local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                          work, lwork, iwork, local_bwork, local_info)
        called = .true.
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (called) then
        if (present(lscale)) lscale(1:n) = local_lscale(1:n)
        if (present(rscale)) rscale(1:n) = local_rscale(1:n)
        if (present(rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv)) rcondv(1:n) = local_rcondv(1:n)
        if (present(abnrm)) abnrm = local_abnrm
        if (present(bbnrm)) bbnrm = local_bbnrm
        if (present(ilo)) ilo = local_ilo
        if (present(ihi)) ihi = local_ihi
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_lscale)) deallocate(local_lscale, stat=deallocation_status)
    if (associated(local_rscale)) deallocate(local_rscale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_bwork)) deallocate(local_bwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggevx:f77_ggevx]].
!> See also: [[mfi_ggevx]], [[f77_ggevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \), together with the
!> balancing and reciprocal condition numbers. Like `mfi_ggev`, real types
!> return the eigenvalues as \( (alphar(j) + i\,alphai(j)) / beta(j) \) via
!> `alphar`/`alphai`/`beta` and pack the eigenvectors of a conjugate pair in
!> two consecutive columns; complex types return `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` eigenvectors, `'B'` both.
!>
!> `lscale`/`rscale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm`/`bbnrm` are the norms of
!> the balanced matrix pair. `rconde`/`rcondv` are set to zero when the
!> selected `sense` does not compute them.
!>
!> `A` and `B` are overwritten; `vl`/`vr`, when present, must be at least
!> `n x n`. `info` follows the LAPACK convention (negative: invalid
!> argument, `n+1`/`n+2`: the QZ iteration or the eigenvector computation
!> failed); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_cggevx(a, b, alpha, beta, balanc, sense, vl, vr, lscale, rscale, &
                             abnrm, bbnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: alpha(:)
    complex(REAL32), intent(out) :: beta(:)
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL32), intent(out), optional :: lscale(:), rscale(:), rconde(:), rcondv(:), abnrm, bbnrm
    integer,     intent(out), optional :: ilo, ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: called
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: local_lscale(:), local_rscale(:), local_rconde(:), local_rcondv(:)
    real(REAL32) :: local_abnrm, local_bbnrm
    integer :: local_ilo, local_ihi
    integer, pointer :: iwork(:)
    logical, pointer :: local_bwork(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    local_lscale => null()
    local_rscale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    local_bwork => null()
    rwork => null()
    allocation_status = 0
    called = .false.
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    local_bbnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(lscale)) then
        if (size(lscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rscale)) then
        if (size(rscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_lscale(max(1,n)), local_rscale(max(1,n)), &
             local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             local_bwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_lscale = 0.0_wp
    local_rscale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,n+2)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,6*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alpha, beta, &
                      local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                      local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                      s_work, lwork, rwork, iwork, local_bwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alpha, beta, &
                          local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                          local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                          work, lwork, rwork, iwork, local_bwork, local_info)
        called = .true.
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (called) then
        if (present(lscale)) lscale(1:n) = local_lscale(1:n)
        if (present(rscale)) rscale(1:n) = local_rscale(1:n)
        if (present(rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv)) rcondv(1:n) = local_rcondv(1:n)
        if (present(abnrm)) abnrm = local_abnrm
        if (present(bbnrm)) bbnrm = local_bbnrm
        if (present(ilo)) ilo = local_ilo
        if (present(ihi)) ihi = local_ihi
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_lscale)) deallocate(local_lscale, stat=deallocation_status)
    if (associated(local_rscale)) deallocate(local_rscale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_bwork)) deallocate(local_bwork, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggevx:f77_ggevx]].
!> See also: [[mfi_ggevx]], [[f77_ggevx]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \), together with the
!> balancing and reciprocal condition numbers. Like `mfi_ggev`, real types
!> return the eigenvalues as \( (alphar(j) + i\,alphai(j)) / beta(j) \) via
!> `alphar`/`alphai`/`beta` and pack the eigenvectors of a conjugate pair in
!> two consecutive columns; complex types return `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `balanc` (default `'B'`) selects the balancing: `'N'` none, `'P'`
!> permute, `'S'` scale, `'B'` both. `sense` (default `'B'` when `rconde`
!> and `rcondv` are present, `'E'` for `rconde` only, `'V'` for `rcondv`
!> only, `'N'` otherwise) selects the condition estimates: `'N'` none,
!> `'E'` eigenvalues, `'V'` eigenvectors, `'B'` both.
!>
!> `lscale`/`rscale` (at least `n`), `rconde`/`rcondv` (at least `n`) and
!> `ilo`/`ihi` describe the balancing; `abnrm`/`bbnrm` are the norms of
!> the balanced matrix pair. `rconde`/`rcondv` are set to zero when the
!> selected `sense` does not compute them.
!>
!> `A` and `B` are overwritten; `vl`/`vr`, when present, must be at least
!> `n x n`. `info` follows the LAPACK convention (negative: invalid
!> argument, `n+1`/`n+2`: the QZ iteration or the eigenvector computation
!> failed); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid wrapper argument).
pure subroutine mfi_zggevx(a, b, alpha, beta, balanc, sense, vl, vr, lscale, rscale, &
                             abnrm, bbnrm, rconde, rcondv, ilo, ihi, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: alpha(:)
    complex(REAL64), intent(out) :: beta(:)
    character, intent(in), optional :: balanc
    character :: local_balanc
    character, intent(in), optional :: sense
    character :: local_sense
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    real(REAL64), intent(out), optional :: lscale(:), rscale(:), rconde(:), rcondv(:), abnrm, bbnrm
    integer,     intent(out), optional :: ilo, ihi
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    logical :: called
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: local_lscale(:), local_rscale(:), local_rconde(:), local_rcondv(:)
    real(REAL64) :: local_abnrm, local_bbnrm
    integer :: local_ilo, local_ihi
    integer, pointer :: iwork(:)
    logical, pointer :: local_bwork(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    local_lscale => null()
    local_rscale => null()
    local_rconde => null()
    local_rcondv => null()
    iwork => null()
    local_bwork => null()
    rwork => null()
    allocation_status = 0
    called = .false.
    local_info = 0
    local_ilo = 0
    local_ihi = 0
    local_abnrm = 0.0_wp
    local_bbnrm = 0.0_wp
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(lscale)) then
        if (size(lscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rscale)) then
        if (size(rscale) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rconde)) then
        if (size(rconde) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(rcondv)) then
        if (size(rcondv) < n) then
            local_info = -1001
            goto 404
        end if
    end if
    if (present(balanc)) then
        local_balanc = balanc
    else
        local_balanc = 'B'
    end if
    if (present(sense)) then
        local_sense = sense
    else if (present(rconde)) then
        if (present(rcondv)) then
            local_sense = 'B'
        else
            local_sense = 'E'
        end if
    else if (present(rcondv)) then
        local_sense = 'V'
    else
        local_sense = 'N'
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vl => vl
        ldvl = max(1,size(vl,1))
        jobvl = 'V'
    else
        local_vl => l_a2
        ldvl = 1
        jobvl = 'N'
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        local_vr => vr
        ldvr = max(1,size(vr,1))
        jobvr = 'V'
    else
        local_vr => l_b2
        ldvr = 1
        jobvr = 'N'
    end if
    allocate(local_lscale(max(1,n)), local_rscale(max(1,n)), &
             local_rconde(max(1,n)), local_rcondv(max(1,n)), &
             local_bwork(max(1,n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    local_lscale = 0.0_wp
    local_rscale = 0.0_wp
    local_rconde = 0.0_wp
    local_rcondv = 0.0_wp
    allocate(iwork(max(1,n+2)), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(max(1,6*n)), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alpha, beta, &
                      local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                      local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                      s_work, lwork, rwork, iwork, local_bwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggevx(local_balanc, jobvl, jobvr, local_sense, n, a, lda, b, ldb, alpha, beta, &
                          local_vl, ldvl, local_vr, ldvr, local_ilo, local_ihi, local_lscale, &
                          local_rscale, local_abnrm, local_bbnrm, local_rconde, local_rcondv, &
                          work, lwork, rwork, iwork, local_bwork, local_info)
        called = .true.
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (called) then
        if (present(lscale)) lscale(1:n) = local_lscale(1:n)
        if (present(rscale)) rscale(1:n) = local_rscale(1:n)
        if (present(rconde)) rconde(1:n) = local_rconde(1:n)
        if (present(rcondv)) rcondv(1:n) = local_rcondv(1:n)
        if (present(abnrm)) abnrm = local_abnrm
        if (present(bbnrm)) bbnrm = local_bbnrm
        if (present(ilo)) ilo = local_ilo
        if (present(ihi)) ihi = local_ihi
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(local_lscale)) deallocate(local_lscale, stat=deallocation_status)
    if (associated(local_rscale)) deallocate(local_rscale, stat=deallocation_status)
    if (associated(local_rconde)) deallocate(local_rconde, stat=deallocation_status)
    if (associated(local_rcondv)) deallocate(local_rcondv, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (associated(local_bwork)) deallocate(local_bwork, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggevx', local_info)
    end if
end subroutine
end module

