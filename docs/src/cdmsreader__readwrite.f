! CDMSreader: reads transition data from the CDMS and determines the average lifetimes of the involved states
! Copyright (c) 2024-2025 Josh Forer <j.forer@posteo.net>
! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
! The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. Copyright (C) 2025 Josh Forer <j.forer@posteo.net>
! ================================================================================================================================ !
module CDMSreader__readwrite

  implicit none

  private

  public :: CDMS_readfile
  public :: CDMS_readfile_hfs
  public :: CDMS_readfile_nohfs

! ================================================================================================================================ !
contains
! ================================================================================================================================ !

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  impure module subroutine CDMS_readfile_hfs(funit_in, funit_out, states_hfs, transitions_hfs)
    !! Read a file containing transitions from the CDMS, get ony states and transitions with hyperfine resolution.
    !! Wrapper for CDMS_readfile.
    use CDMSreader__types, only: asymtop_state_hfs, asymtop_state_nohfs, asymtop_transition_hfs, asymtop_transition_nohfs
    implicit none
    integer, intent(in) :: funit_in
      !! File unit for the CDMS data
    integer, intent(in) :: funit_out
      !! File unti for the processed data. If funit is 0, do not write output
    type(asymtop_state_hfs),     intent(out), allocatable :: states_hfs(:)
      !! Array of states with hyperfine resolution
    type(asymtop_transition_hfs), intent(out), allocatable :: transitions_hfs(:)
      !! Array of transitions with hyperfine resolution

    type(asymtop_state_nohfs),     allocatable :: states_nohfs(:)
      !! Dummy array of states statistically averaged over hyperfine levels
    type(asymtop_transition_nohfs), allocatable :: transitions_nohfs(:)
      !! Dummy array of transitions avveraged over hyperfine levels

    call CDMS_readfile(funit_in, funit_out, .true., .false., states_hfs, states_nohfs, transitions_hfs, transitions_nohfs)

  end subroutine CDMS_readfile_hfs

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  impure module subroutine CDMS_readfile_nohfs(funit_in, funit_out, states_nohfs, transitions_nohfs)
    !! Read a file containing transitions from the CDMS, get ony states and transitions without hyperfine resolution.
    !! Wrapper for CDMS_readfile.
    use CDMSreader__types, only: asymtop_state_hfs, asymtop_state_nohfs, asymtop_transition_hfs, asymtop_transition_nohfs
    implicit none
    integer, intent(in) :: funit_in
      !! File unit for the CDMS data
    integer, intent(in) :: funit_out
      !! File unti for the processed data. If funit is 0, do not write output
    type(asymtop_state_nohfs),     intent(out), allocatable :: states_nohfs(:)
      !! Array of states statistically averaged over hyperfine levels
    type(asymtop_transition_nohfs), intent(out), allocatable :: transitions_nohfs(:)
      !! Array of transitions avveraged over hyperfine levels

    type(asymtop_state_hfs),  allocatable :: states_hfs(:)
      !! Dummy array of states with hyperfine resolution
    type(asymtop_transition_hfs), allocatable :: transitions_hfs(:)
      !! Dummy array of transitions with hyperfine resolution

    call CDMS_readfile(funit_in, funit_out, .false., .true., states_hfs, states_nohfs, transitions_hfs, transitions_nohfs)

  end subroutine CDMS_readfile_nohfs

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  impure module subroutine CDMS_readfile( funit_in, funit_out, return_hfs, return_nohfs &
                                        , states_hfs, states_nohfs, transitions_hfs, transitions_nohfs)
    !! Read a file containing transitions from the CDMS

    use CDMSreader__types,             only : dp, asymtop_state_hfs, asymtop_transition, add_to &
                                            , sort_last_transition, find_state_number, sort_last_state, asymtop_state_nohfs &
                                            , asymtop_state, make_asymtop_state, sort_states &
                                            , asymtop_transition, asymtop_transition_nohfs, asymtop_transition_hfs &
                                            , find_transition_number, sort_transitions
    use CDMSreader__system,            only : die
    use CDMSreader__constants,         only : invcm2Hz
    use, intrinsic :: iso_fortran_env, only : iostat_end, stderr => error_unit

    implicit none

    integer, intent(in) :: funit_in
      !! File unit for the CDMS data. Must refer to a stream, like stdin or an opened file
    integer, intent(in) :: funit_out
      !! File unti for the processed data. If funit is 0, do not write output. Must refer to
      !! a stream, like stdout or an opened file
    logical, intent(in) :: return_hfs
      !! Return states and transition arrays for hyperfine data ?
    logical, intent(in) :: return_nohfs
      !! Return states and transition arrays for non-hyperfine data ?
    type(asymtop_state_hfs),     intent(out), allocatable :: states_hfs(:)
      !! Array of states with hyperfine resolution
    type(asymtop_state_nohfs),     intent(out), allocatable :: states_nohfs(:)
      !! Array of states statistically averaged over hyperfine levels
    type(asymtop_transition_hfs), intent(out), allocatable :: transitions_hfs(:)
      !! Array of transitions with hyperfine resolution
    type(asymtop_transition_nohfs), intent(out), allocatable :: transitions_nohfs(:)
      !! Array of transitions avveraged over hyperfine levels

    ! -- data in the cat file
    integer      :: DR
      !! Degrees of freedom in the rotational partition function (0 for atoms, 2 for linear molecules, and 3 for nonlinear molecules)
    integer      :: GUP
      !! Upper state degeneracy, gup = gI * gF, where gF = 2F+1
    integer      :: TAG
      !! Species tag or molecular identifier. A negative value flags that the line frequency has been measured in the laboratory.
      !! The absolute value of TAG is then the species tag (as given in line 2 of file.int above) and ERR is the reported experimental
      !! error.
    integer :: qnfmt
      !! Identifies the format of the quantum numbers given in the field QN.
    real(dp)     :: freq
      !! Frequency of the transition
    real(dp)     :: err
      !! Estimated or experimental error (999.9999 indicates error is larger)
    real(dp)     :: EinstA
      !! The Einstein A coefficient
    real(dp)     :: elo, eup
      !! state energy in cm–1
    integer :: QN(12)
      !! Twice the quantum numbers numbers. These are integers but are converted in the reading routine from their coding format
      !! according to QNFMT. Upper state quanta start in character 1. Lower state quanta start in character 14 (element 7).
      !! Unused quanta are blank, quanta whose magnitude is larger than 99 or smaller than –9 are shown with alphabetic characters
      !! or **. Quanta between –10 and –19 are shown as a0 through a9. Similarly, –20 is b0, etc., up to –259, which is shown as z9.
      !! Quanta between 100 and 109 are shown as A0 through A9. Similarly, 110 is B0, etc., up to 359, which is shown as Z9.
    character(:), allocatable :: mol

    integer :: degenup, degenlo, dNup, dNlo, dKaup, dKalo, dKcup, dKclo, dJup, dJlo, dItotup, dItotlo

    integer                   :: io
    logical                   :: skip

    type(asymtop_state_hfs) :: up_hfs
    type(asymtop_state_hfs) :: lo_hfs
    ! type(asymtop_state_hfs),  allocatable :: states_hfs(:)

    type(asymtop_state_nohfs) :: up_nohfs
    type(asymtop_state_nohfs) :: lo_nohfs
    ! type(asymtop_state_nohfs),  allocatable :: states_nohfs(:)

    type(asymtop_transition_hfs)   :: transition_hfs
    type(asymtop_transition_nohfs) :: transition_nohfs

    integer :: i
    integer :: Q
      !! the number in square brackets in the table
    integer :: H
      !! binary code to indicate which of the last three quantum numbers are half integer quanta (1 indicates that F is half integer)
      !! The least significant b it of H refers to the F quantum number and is 1 if F is half integer.
    character(3) :: Hchar
    integer :: Hbits(3)
      !! Binary code representing which of the last three quantum numbesr are integral (0) or half integral (1)
    integer :: NQN
      !! number of quanta per state
    integer :: R

    integer :: iup, ilo, iup_nohfs, ilo_nohfs
    integer :: itran, iclass

    logical :: line_has_hfs, file_has_hfs !! HFS inlucded for this ?
    logical :: warned(4)
    integer :: nlines  !! # of data lines 2 read
    integer :: nskipped_v !! # of data lines 2 skip because v≠0
    integer :: nskipped_dup !! # of data lines skipped because the same pair of states has already been used

    real(dp) :: spinweight(4), w
    character(*), parameter :: parity(0:1) = [character(4) :: "even", "odd "]

    nlines       = 0
    nskipped_v   = 0
    nskipped_dup = 0
    file_has_hfs = .true.
    warned(:)    = .false.

    lines: do

      call CDMS_readline(funit_in, freq, err, EinstA, dr, elo, gup, tag, qnfmt, QN(1:12), mol, io, skip, "#")

      if(io   .eq.  iostat_end) exit
      if(skip .eqv. .true.)     cycle

      ! -- we actually read log10(A)
      EinstA = 10**EinstA

      ! -- make sure freq is in inverse centimeters. If the uncertainty is < 0, then this is the case. Otherwise,
      !    it's in MHz. Energy seems to always be in inverse centimeters. The Einstein coefficients need to be converted
      !    to 1/s if the frequencies are given in inverse centimeters
      if( err .ge. 0 ) then
        err    = err  * 1.0e6_dp / invcm2Hz
        freq   = freq * 1.0e6_dp / invcm2Hz
      else
        EinstA = EinstA / (invcm2hz * 1.0e-6_dp)
        err = -err
      endif

      ! -- decrypt the qnfmt message
      Q   = qnfmt / 100
      R   = mod(qnfmt, 100)
      H   = R / 10
      NQN = mod(R, 10)

      if(Q*100 + H*10 + NQN .ne. qnfmt) call die("Problem reading qnfmt")

      ! -- decrypt H
      write(Hchar, "(b3.3)") H
      read(Hchar, *) H
      R = mod(H, 10)
      Hbits = [H/100, R/10, mod(R, 10)]

      if(any(Hbits .lt. 0 .OR. Hbits .gt. 1)) call die("Somehow extracted a bit that is neither 0 nor 1")

      if(Q .eq. 23 .AND. NQN .eq. 6) then
        line_has_hfs = .true.
      elseif( (Q .eq. 3 .AND. NQN .eq. 3) .OR. (Q .eq. 14 .AND. NQN .eq. 4) ) then
        line_has_hfs = .false.
      else
        write(stderr, *)
        write(stderr, '("DETECTED QNFMT: ", I0,/)') qnfmt
        write(stderr, '("ACCEPTED QNFMT: ", /, 3(/,2X,A), /)') &
            "23*6 (asymtop, N Ka Kc J Itot F)"&
          , "303  (asymtop, N Ka Kc)" &
          , "1404 (asymtop, N Ka Kc v)"
        call die("Unsupported QNFMT")
      endif

      nlines = nlines + 1
      if(nlines .eq. 1) file_has_hfs = line_has_hfs
      if(line_has_hfs .neqv. file_has_hfs) call die("File mixes lines with and wihtout hyperfine structure")

      eup = freq + elo

      line_nohfs: if(.not. file_has_hfs) then

        ! -- keep only the lowest state number (for now ?)
        if(Q .eq. 14) then
          if(QN(4) .ne. 0 .OR. QN(10) .ne. 0) then
            nskipped_v = nskipped_v + 1
            cycle lines
          endif
        endif

        lo_nohfs = make_asymtop_state( dN = 2*QN(7), dKa = 2*QN(8), dKc = 2*QN(9), E = elo, EinstA = 0.0_dp, degen = 0   )
        up_nohfs = make_asymtop_state( dN = 2*QN(1), dKa = 2*QN(2), dKc = 2*QN(3), E = eup, EinstA = 0.0_dp, degen = gup )

        ! -- catalogue only gives gup do lower state degeneracies stay 0 until they're upper states
        call find_state_number(lo_nohfs, states_nohfs, ilo_nohfs)
        if(ilo_nohfs .eq. 0) then
          call add_to(lo_nohfs, states_nohfs)
          ilo_nohfs = size(states_nohfs, 1)
        endif
        call find_state_number(up_nohfs, states_nohfs, iup_nohfs)
        if(iup_nohfs .eq. 0) then
          call add_to(up_nohfs, states_nohfs)
          iup_nohfs = size(states_nohfs, 1)
        endif
        if(states_nohfs(iup_nohfs) % degen .eq. 0) states_nohfs(iup_nohfs) % degen = gup

        transition_nohfs = asymtop_transition_nohfs( up = up_nohfs, lo = lo_nohfs, freq = freq &
                                                   , EinstA = EinstA, err = err, dr = dr, gup = gup)

        call find_transition_number(transition_nohfs, transitions_nohfs, itran)
        if(itran .ne. 0) then
          ! -- keep the first duplicate
          nskipped_dup = nskipped_dup + 1
          cycle lines
        endif
        call add_to(transition_nohfs, transitions_nohfs)

        ! -- total decay rate from hi
        states_nohfs(iup_nohfs) % EinstA = states_nohfs(iup_Nohfs) % EinstA + EinstA

        cycle lines

      endif line_nohfs

      dNup    = 2*QN(1)
      dKaup   = 2*QN(2)
      dKcup   = 2*QN(3)
      dNlo    = 2*QN(7)
      dKalo   = 2*QN(8)
      dKclo   = 2*QN(9)
      dJup    = 2*QN(4)   - Hbits(1)
      dJlo    = 2*QN(10)  - Hbits(1)
      dItotup = 2*QN(5)   - Hbits(2)
      dItotlo = 2*QN(11)  - Hbits(2)
      degenup = (2*QN(6)  - Hbits(3)) + 1
      degenlo = (2*QN(12) - Hbits(3)) + 1

      ! -- create the upper and lower state
      up_nohfs = make_asymtop_state( dN = dNup, dKa = dKaup, dKc = dKcup, E = 0.0_dp, EinstA = 0.0_dp, degen = 0 )
      lo_nohfs = make_asymtop_state( dN = dNlo, dKa = dKalo, dKc = dKclo, E = 0.0_dp, EinstA = 0.0_dp, degen = 0 )

      ! -- add non HFS states to array if desired
      if(return_nohfs .eqv. .true.) then

        ! -- add lower non hfs state to states array if it's not already there
        !    and keep track of the lower state's index
        call find_state_number(lo_nohfs, states_nohfs, ilo_nohfs)
        if(ilo_nohfs .eq. 0) then
          call add_to(lo_nohfs, states_nohfs)
          ilo_nohfs = size(states_nohfs, 1)
        endif

        ! -- add upper non hfs state to states array if it's not already there
        !    and keep track of the upper state's index
        call find_state_number(up_nohfs, states_nohfs, iup_nohfs)
        if(iup_nohfs .eq. 0) then
          call add_to(up_nohfs, states_nohfs)
          iup_nohfs = size(states_nohfs, 1)
        endif
      endif

      ! -- create the state with hyperfine splitting
      up_hfs = make_asymtop_state( up_nohfs % dN, up_nohfs % dKa, up_nohfs % dKc, dJ = dJup, dItot = dItotup, dF = degenup - 1 &
                                 , E = eup, EinstA = 0.0_dp &
           )
      lo_hfs = make_asymtop_state( lo_nohfs % dN, lo_nohfs % dKa, lo_nohfs % dKc, dJ = dJlo, dItot = dItotlo, dF = degenlo - 1 &
                                 , E = elo, EinstA = 0.0_dp &
           )
      transition_hfs = asymtop_transition_hfs( up = up_hfs, lo = lo_hfs, freq = freq, EinstA = EinstA, err = err &
                                             , dr = dr, gup = degenup                                                &
           )

      if( return_nohfs .eqv. .true. ) then
        ! -- creat non HFS transition (with appropriate weighting so that we can
        !    properly finalize these
        transition_nohfs = asymtop_transition_nohfs( up = up_nohfs, lo = lo_nohfs &
                                                   , freq = freq * degenup        &
                                                   , EinstA = EinstA * degenup    &
                                                   , err = (err*degenup)**2       &
                                                   , dr = dr, gup = degenup)
                                                   ! , dr = dr, gup = (dJup+1)*(dItotUp+1))
        ! -- add a non HFS transition to the array of transitions if requested
        call find_transition_number(transition_nohfs, transitions_nohfs, itran)
        if(itran .eq. 0) then
          call add_to(transition_nohfs, transitions_nohfs)
        else
          ! -- if this transition already exists, accumulate values for averaging later
          associate(t => transition_nohfs, ti => transitions_nohfs(itran))
            ti % gup    = ti % gup    + t % gup
            ti % freq   = ti % freq   + t % freq
            ti % EinstA = ti % EinstA + t % EinstA
            ti % err    = ti % err    + t % err
          end associate
        endif
      endif

      ! -- add lower hfs state to states array if it's not already there
      !    and keep track of the lower state's index. A new hfs state means
      !    that we have to add its energy and degeneracy to the non hfs state
      call find_state_number(lo_hfs, states_hfs, ilo)
      if(ilo .eq. 0) then
        call add_to(lo_hfs, states_hfs)
        call sort_last_state(states_hfs, ilo)
        ! -- new hfs state, add to corresponding non hfs state
        if(return_nohfs .eqv. .true.) then
        associate(state_nohfs => states_nohfs(ilo_nohfs))
          state_nohfs % E     = state_nohfs % E     + Elo * degenlo
          state_nohfs % degen = state_nohfs % degen + degenlo
        end associate
        endif
      endif

      ! -- add upper hfs state to states array if it's not already there
      !    and keep track of the upper state's index. A new hfs state means
      !    that we have to add its energy and degeneracy to the non hfs state
      call find_state_number(up_hfs, states_hfs, iup)
      if(iup .eq. 0) then
        call add_to(up_hfs, states_hfs)
        call sort_last_state(states_hfs, iup)
        ! -- new hfs state, add to corresponding non hfs state
        if(return_nohfs .eqv. .true.) then
        associate(state_nohfs => states_nohfs(iup_nohfs))
          state_nohfs % E      = state_nohfs % E      + Eup    * degenup
          state_nohfs % degen  = state_nohfs % degen  + degenup
        end associate
        endif
      endif

      ! -- add the current transition's Einstein coefficient to the higher state's total Einstein coefficient
      !    HFS and non HFS
      if(return_nohfs .eqv. .true.) states_nohfs(iup_nohfs) % EinstA  = states_nohfs(iup_nohfs) % EinstA  + EinstA * degenup
      states_hfs(iup) % EinstA  = states_hfs(iup)         % EinstA  + EinstA

      if(return_hfs .eqv. .true.) then
        call add_to(transition_hfs, transitions_hfs) ! -- assumes unique lines and does not check if we already have them in the array
        call sort_last_transition(transitions_hfs)
      endif

    enddo lines

    if(nlines       .eq. 0) call die("No transitions found in the CDMS file !")
    if(nskipped_v   .gt. 0) write(stderr, '("CDMSreader: skipped ", I0, " line(s) with state number v≠0 !")')        nskipped_v
    if(nskipped_dup .gt. 0) write(stderr, '("CDMSreader: skipped ", I0, " line(s) that repeat a pair of states !")') nskipped_dup

    nohfs: if(.not. file_has_hfs) then

      if(.not. allocated(transitions_nohfs)) call die("No transitions with state number v=0 were found in the CDMS file !")

      ! -- degeneracies of states that are never upper states
      spinweight(:) = 0.0_dp
      do i=1, size(states_nohfs, 1) ; associate(st => states_nohfs(i))
        if(st % degen .eq. 0) cycle
        iclass = 1 + modulo(st % dKa/2, 2) + 2*modulo(st % dKc/2, 2)
        w = real(st % degen, kind=dp) / (st%dN + 1)
        if(spinweight(iclass) .eq. 0.0_dp) then
          spinweight(iclass) = w
        elseif(abs(w - spinweight(iclass)) .gt. 1e-6_dp * w .AND. .not. warned(iclass)) then
          warned(iclass) = .true.
          write(stderr, '("CDMSreader: warning: the spin weight GUP/(2N+1) is NOT the same for all states with Ka ", A &
            & , ", Kc ", A, ". Degeneracies not explicitly determined from that class may be wrong !")')                 &
          trim(parity(modulo(st%dKa/2, 2))), trim(parity(modulo(st % dKc/2, 2)))
        endif
      end associate ; enddo

      do i=1, size(states_nohfs, 1) ; associate(st => states_nohfs(i))
        if(st % degen .ne. 0) cycle
        iclass = 1 + modulo(st%dKa/2, 2) + 2*modulo(st % dKc/2, 2)
        if(spinweight(iclass) .gt. 0.0_dp) then
          st%degen = nint(spinweight(iclass) * (st%dN + 1))
        else
          ! -- nothing to go by
          st % degen = st%dN + 1
          write(stderr, '("CDMSreader: warning: no upper state with Ka ", A, ", Kc ", A, " from which to&
            & take the spin weight. The degeneracy of N Ka Kc = ", 3(I0,1X), "is set to 2N+1 = ", I0)') &
            trim(parity(modulo(st%dKa/2,2))), trim(parity(modulo(st%dKc/2,2))), st%dN/2, st%dKa/2, st%dKc/2, st%degen
        endif
      end associate ; enddo

      call sort_states(states_nohfs)

      ! -- give the transitions the final version of their states with degen and total decay rate
      do i=1, size(transitions_nohfs, 1)
        call find_state_number(transitions_nohfs(i) % up, states_nohfs, iup)
        call find_state_number(transitions_nohfs(i) % lo, states_nohfs, ilo)
        transitions_nohfs(i) % up = states_nohfs(iup)
        transitions_nohfs(i) % lo = states_nohfs(ilo)
      enddo

      call sort_transitions(transitions_nohfs)

      call write_states(funit_out,      states_nohfs)
      call write_transitions(funit_out, transitions_nohfs)

      return

    endif nohfs

    write_nohfs: if(return_nohfs .eqv. .true.) then

      ! -- finalize the non hfs states
      finalize_states_nohfs: do i = 1, size(states_nohfs, 1)
      associate(state_nohfs => states_nohfs(i))
        state_nohfs % E      = state_nohfs % E      / state_nohfs % degen
        state_nohfs % EinstA = state_nohfs % EinstA / state_nohfs % degen
      end associate
      enddo finalize_states_nohfs

      ! -- sort these now that their energies are finalized
      call sort_states(states_nohfs)

      ! -- finalize the non hfs transitions
      finalize_transitions_nohfs: do i = 1, size(transitions_nohfs, 1)

        associate(ti => transitions_nohfs(i), states => states_nohfs)
        ! type is (asymtop_transition_nohfs)

          ! -- update the energy information of the states involved in
          !    the transition so that the transitions can be sorted
          ! select type(states => states_nohfs)
          ! type is (asymtop_state_nohfs)

          call find_state_number(ti%up, states_nohfs, iup)
          call find_state_number(ti%lo, states_nohfs, ilo)
          ti % up = states(iup)
          ti % lo = states(ilo)

          ! -- divide the accumulated quantities by their summed weights.
          ti % EinstA = ti % EinstA    / ti % up % degen
          ti % freq   = ti % freq      / ti % gup
          ti % err    = sqrt(ti % err) / ti % gup
          ti % gup    = ti % up % degen

          if(iup .eq. 0 .OR. ilo .eq. 0) then
            call die("Unfound state in the array of states during non-HFS transition finalization !")
          endif

        end associate

      enddo finalize_transitions_nohfs

      ! -- sort these now that their energies are finalized
      call sort_transitions(transitions_nohfs)

      call write_states(funit_out, states_nohfs)

    endif write_nohfs

    ! call sort_transitions(transitions_hfs)
    if(return_hfs   .eqv. .true.) call write_states(funit_out,      states_hfs)
    if(return_nohfs .eqv. .true.) call write_transitions(funit_out, transitions_nohfs)
    if(return_hfs   .eqv. .true.) call write_transitions(funit_out, transitions_hfs)

    if(.not. return_hfs .AND. allocated(states_hfs)) deallocate(states_hfs)

  end subroutine CDMS_readfile

! ---------------------------------------------------------------------------------------------------------------------------------!
impure module subroutine CDMS_readline(funit, freq, err, EinstA, dr, elo, gup, tag, qnfmt, QN, mol, io, skip, comment_char_in)
  !!  Read "cat" file from the CDMS contents into appropriate arrays, with the capability to skip lines that are well-commented or blank
  !!  the comment character defaults to "#", but can be set to anything not in the character NUMERIC also not whitespace

  use CDMSreader__types,             only : dp
  use CDMSreader__system,            only : die
  use, intrinsic :: iso_fortran_env, only : iostat_end

  implicit none

  integer,      intent(in)  :: funit
  integer,      intent(out) :: DR
    !! Degrees of freedom in the rotational partition function (0 for atoms, 2 for linear molecules, and 3 for nonlinear molecules)
  integer,      intent(out) :: GUP
    !! Upper state degeneracy
  integer,      intent(out) :: TAG
    !! Species tag or molecular identifier. A negative value flags that the line frequency has been measured in the laboratory.
    !! The absolute value of TAG is then the species tag (as given in line 2 of file.int above) and ERR is the reported experimental
    !! error.
  integer, intent(out) :: qnfmt
    !! Identifies the format of the quantum numbers given in the field QN.
  real(dp),     intent(out) :: freq
    !! Frequency of the line
  real(dp),     intent(out) :: err
    !! Estimated or experimental error (999.9999 indicates error is larger)
  real(dp),     intent(out) :: EinstA
    !! The Einstein A coefficient
  real(dp),     intent(out) :: ELO
    !! Lower state energy in cm–1
  integer, intent(out) :: qn(12)
    !! Twice the quantum numbers numbers. These are integers but are converted from their coding format
    !! according to QNFMT. Upper state quanta start in character 1. Lower state quanta start in character 14 (element 7).
    !! Unused quanta are blank, quanta whose magnitude is larger than 99 or smaller than –9 are shown with alphabetic characters
    !! or **. Quanta between –10 and –19 are shown as a0 through a9. Similarly, –20 is b0, etc., up to –259, which is shown as z9.
    !! Quanta between 100 and 109 are shown as A0 through A9. Similarly, 110 is B0, etc., up to 359, which is shown as Z9.
  character(:), intent(out), allocatable :: mol
  integer, intent(out) :: io
  logical, intent(out) :: skip
  character(1), intent(in),  optional :: comment_char_in
  character(2) :: qnchar(12)
    !! The quantum numbers as characters (this is what is read from the CDMS file)

  character(*), parameter :: CDMS_fmt = "(A13, 2A11, I2, A10, A3, I7, I4, 12A2, A)" ! Valid for einstein coeffs
  ! character(53), parameter :: CDMS_fmt = "(F13.6, F11.7, F11.4, I2, F10.4, I3, I7, I4, 12A2, A)" ! Valid for einstein coeffs
  character(*), parameter :: numeric = "0123456789.+-"
  character(*), parameter :: CAPS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
  character(*), parameter :: alphanumeric = "ABCDEFGHIJKLMNOPQRSTUVWXYZ&
                                             &abcdefghijklmnopqrstuvwxyz&
                                             &0123456789.+-"

  character(1) :: comment_char
  integer :: commentStart
  integer :: alphanumericEnd
  character(100) :: line
  character(13) :: freqchar
  character(11) :: errchar, EinstAchar
  character(10) :: elochar
  character(3)  :: gupchar

  skip = .false.

  ! -- set different comment character maybe
  comment_char = "#" ; if(present(comment_char_in)) comment_char = comment_char_in

  read(funit, "(A)", iostat=io) line

  if(io.eq.iostat_end) return
  if(io.ne.0) call die("Problem reading the line: " // line)

  ! -- avoid comments and prune the line
  alphanumericEnd   = scan(line,alphanumeric, .true.) ! -- find position of last  alphanumeric character
  commentStart      = scan(line,comment_char) ! -- find position of first comment character
  if(commentStart .gt. 0) then
    line = line(1:min(commentStart-1, alphanumericEnd)) ! -- prune line
  else
    line = line(1:alphanumericEnd)
  endif
  if(trim(line) .eq. "") skip = .true.

  if(skip .eqv. .true.) return

  allocate(character(100) :: mol)

  ! -- read into variables
  read(line, CDMS_fmt) freqchar, errchar, EinstAchar, dr, elochar, gupchar, tag, qnfmt, qnchar(1:12), mol

  ! -- char -> real
  read(freqchar, *)   freq
  read(EinstAchar, *) EinstA
  read(errchar, *)    err
  read(elochar, *)    elo

  ! -- degeneracies above 999 are written with a leading letter: A00 = 1000, B00 = 1100, ..
  if(scan(gupchar(1:1), CAPS) .eq. 1) then
    read(gupchar(2:3), '(I2)') gup
    gup = gup + 100 * (ichar(gupchar(1:1)) - ichar("A") + 10)
  else
    read(gupchar, '(I3)') gup
  endif

  ! -- convert and trim output
  qn = charQN2int(qnchar)
  mol = trim(mol)

end subroutine CDMS_readline

! ---------------------------------------------------------------------------------------------------------------------------------!
impure elemental function charQN2int(QNchar) result(res)
  !! Converts the CDMS 2-character representation of integers to actual integers
  use CDMSreader__system, only : die

  implicit none

  character(2), intent(in) :: QNchar
  integer :: res

  character(1), parameter :: uppercase(26) = ["A","B","C","D","E","F","G","H","I","J","K","L","M","N","O","P","Q","R","S","T","U"&
                                             ,"V","W","X","Y","Z"]
  character(1), parameter :: lowercase(26) = ["a","b","c","d","e","f","g","h","i","j","k","l","m","n","o","p","q","r","s","t","u"&
                                             ,"v","w","x","y","z"]
  character(1), parameter :: integers(10) = ["0","1","2","3","4","5","6","7","8","9"]

  integer :: int1, int2

  ! -- unused quantum numbers are blank
  if(QNchar .eq. "  ") then
    res = 0
    return
  endif

  ! -- second characters should always be an integer
  if(all( QNchar(2:2) .ne. integers )) call die("Coul not determine the quantum number " // QNchar)
  read(QNchar(2:2), "(I1)") int2

  ! -- first character
  if(any( QNchar(1:1) .eq. uppercase )) then
    ! -- A0 = 100, ..., A9 = 109, B0 = 110, ..., Z9 = 359
    int1 = ichar(QNchar(1:1)) - ichar("A") + 10
    res = int1*10 + int2
  elseif(any( QNchar(1:1) .eq. lowercase )) then
    ! -- a0 = -10, .., a9 = -19, b0 = -20, ...
    int1 = ichar(QNchar(1:1)) - ichar("a") + 1
    res = -(int1*10 + int2)
  elseif(QNchar(1:1) .eq. " ") then
    res = int2
  elseif(QNchar(1:1) .eq. "-") then
    res = -int2
  elseif(any( QNchar(1:1) .eq. integers )) then
    read(QNchar(1:1), "(I1)") int1
    res = int1*10 + int2
  else
    call die("Could not determine the quantum number " // QNchar)
  endif

contains

  ! ------------------------------------------------------------------------------------------------------------------------------ !
  pure elemental function to_uppercase(str) result(res)
    implicit none
    character(*), intent(in) :: str
    character(len(str)) :: res
    integer :: i,n
    integer :: ic
    res = str
    n = len(res)
    do i=1,n
      ic = ichar(res(i:i))
      if(ic.ge.97 .AND. ic .le.122) res(i:i) = char(ic-32)
    enddo
  end function to_uppercase

end function charQN2int

! -------------------------------------------------------------------------------------------------------------------------------- !
subroutine write_transitions(funit, transitions)
  !! Writes the transitions in a legible format to the designated file unit
  use CDMSreader__types,     only: dp, asymtop_transition, asymtop_transition_hfs, asymtop_transition_nohfs
  use CDMSreader__system,    only: die
  use CDMSreader__constants, only: au2ev, au2invcm

  implicit none

  integer, intent(in) :: funit
    !! The file unit
  class(asymtop_transition), intent(in) :: transitions(:)
    !! The array of transitions

  real(dp), parameter :: float_lbound = 1e-2_dp
  real(dp), parameter :: float_ubound = 9.9e5_dp

  integer :: i, n
  real(dp) :: E, err, EinstA, lifetime
  character(*), parameter :: header_fmt_hfs   = '(A, 6(A6, 1X), 2X, A, 6(A6, 1X), 4A15)'
  character(*), parameter :: header_fmt_nohfs = '(A, 3(A6, 1X), 2X, A, 3(A6, 1X), 4A15)'
  character(*), parameter :: float_fmt = '(F15.6)'
  character(*), parameter :: exp_fmt   = '(E15.6)'

  if(funit .eq. 0) return

  ! -- initial space
  write(funit, *)

  n = size(transitions, 1)

  ! -- change header based on first element, assume all transitions are of same type
  select type(t => transitions(1))
  type is (asymtop_transition_hfs)
    write(funit, header_fmt_hfs) "# "                                    &
          , "N",       "Ka",        "Kc",      "J",  "Itot",  "F", "<--" &
          , "N'",      "Ka'",       "Kc'",     "J'", "Itot'", "F'"       &
          , "E (meV)", "err (meV)", "A (s⁻¹)", "τ (s)"
  type is (asymtop_transition_nohfs)
    write(funit, header_fmt_nohfs) "# "         &
          , "N",       "Ka",        "Kc", "<--" &
          , "N'",      "Ka'",       "Kc'"       &
          , "E (meV)", "err (meV)", "A (s⁻¹)", "τ (s)"
  class default
    call die("Unidentified type for the first element of the transitions array")
  end select

  do i = 1, n

    select type(t => transitions(i))
    type is (asymtop_transition_hfs)
      write(funit, '(2X)', advance = 'no')
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dN)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dKa)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dKc)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dJ)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dItot)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dF)
      write(funit, '(2X, 1A)', advance = 'no') "<--"
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dN)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dKa)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dKc)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dJ)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dItot)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dF)
    type is (asymtop_transition_nohfs)
      write(funit, '(2X)', advance = 'no')
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dN)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dKa)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % lo % dKc)
      write(funit, '(2X, 1A)', advance = 'no') "<--"
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dN)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dKa)
      write(funit, '(A6, 1X)', advance = 'no') doubleint2char(t % up % dKc)
    end select

    E        = transitions(i) % freq
    err      = transitions(i) % err
    EinstA   = transitions(i) % EinstA
    lifetime = 1/EinstA

    ! -- invcm -> meV
    E   = E   / au2invcm * au2ev * 1000
    err = err / au2invcm * au2ev * 1000

    ! -- write energy to character
    if(E .eq. 0 .OR. (E .ge. float_lbound .AND. E .le. float_ubound)) then
      write(funit, float_fmt, advance = 'no') E
    else
      write(funit, exp_fmt, advance = 'no') E
    endif

    ! -- write error to character
    if(err .eq. 0 .OR. (err .ge. float_lbound .AND. err .le. float_ubound)) then
      write(funit, float_fmt, advance = 'no') err
    else
      write(funit, exp_fmt, advance = 'no') err
    endif

    ! -- write Einstein A to character
    if(EinstA .eq. 0 .OR. (EinstA .ge. float_lbound .AND. EinstA .le. float_ubound)) then
      write(funit, float_fmt, advance = 'no') EinstA
    else
      write(funit, exp_fmt, advance = 'no') EinstA
    endif

    ! -- write lifetime to character
    if(lifetime .eq. 0 .OR. (lifetime .ge. float_lbound .AND. lifetime .le. float_ubound)) then
      write(funit, float_fmt) lifetime
    else
      write(funit, exp_fmt) lifetime
    endif

  enddo

end subroutine write_transitions

! -------------------------------------------------------------------------------------------------------------------------------- !
subroutine write_states(funit, states)
  !! Writes the states in a legible format to the designated file unit
  use CDMSreader__types,     only: asymtop_state, asymtop_state_hfs, asymtop_state_nohfs, dp
  use CDMSreader__system,    only: die
  use CDMSreader__constants, only: au2ev, au2invcm

  implicit none

  integer, intent(in) :: funit
    !! The file unit
  class(asymtop_state), intent(in) :: states(:)
    !! The array of states

  integer :: n, i
  integer :: degen
  real(dp) :: E, EinstA, lifetime
  real(dp), parameter :: float_lbound = 1e-2_dp
  real(dp), parameter :: float_ubound = 9.9e5_dp
  character(:), allocatable :: charN, charKa, charKc, charJ, charItot, charF
  character(*), parameter :: header_fmt_hfs   = '(A, 6A6, A15, A15)'
  character(*), parameter :: header_fmt_nohfs = '(A, 4A6, A15, A15)'
  character(*), parameter :: body_fmt_hfs     = '(2X, 6A6)'
  character(*), parameter :: body_fmt_nohfs   = '(2X, 3A6, I6)'

  if(funit .eq. 0) return

  n = size(states, 1)

  ! -- choose appropriate header
  select type (s1 => states(1))
  type is (asymtop_state_hfs)
    write(funit, header_fmt_hfs) "# ", "N", "Ka", "Kc", "J", "Itot", "F", "energy (meV)", "lifetime (s)"
  type is (asymtop_state_nohfs)
    write(funit, header_fmt_nohfs) "# ", "N", "Ka", "Kc", "degen", "energy (meV)", "lifetime (s)"
  class default
    call die("Invalid type for element 1 of the states array in the write procedure")
  end select

  do i = 1, n
    charN    = doubleint2char(states(i) % dN)
    charKa   = doubleint2char(states(i) % dKa)
    charKc   = doubleint2char(states(i) % dKc)
    E = states(i) % E
    EinstA = states(i) % EinstA
    if(EinstA .ne. 0) lifetime = 1/EinstA

    ! -- invcm -> meV
    E = E / au2invcm * au2ev * 1000

    ! -- print the corresponding infor for this type of state
    select type (si => states(i))
    type is (asymtop_state_nohfs)

      degen = si % degen
      write(funit, body_fmt_nohfs, advance = "no") charN, charKa, charKc, degen
      if(E.eq.0 .OR. (E .ge. float_lbound .AND. E .lt. float_ubound)) then
        write(funit, '(F15.6)', advance = "no") E
      else
        write(funit, '(E15.6)', advance = "no") E
      endif


    type is (asymtop_state_hfs)

      charJ    = doubleint2char(si % dJ)
      charItot = doubleint2char(si % dItot)
      charF    = doubleint2char(si % dF)
      write(funit, body_fmt_hfs, advance = "no") charN, charKa, charKc, charJ, charItot, charF

      if(E.eq.0 .OR. (E .ge. float_lbound .AND. E .lt. float_ubound)) then
        write(funit, '(F15.6)', advance = "no") E
      else
        write(funit, '(E15.6)', advance = "no") E
      endif

    class default

      call die("Invalid type detected in the states array in the write procedure")

    end select

    ! -- print the lifetimes with their calculated uncertainties
    if(EinstA .eq. 0) then
      write(funit, '(A15)') "inf"
    elseif(lifetime .lt. float_lbound .OR. lifetime .ge. float_ubound) then
      write(funit, '(E15.6)') lifetime
    else
      write(funit, '(F15.6)') lifetime
    endif

  enddo

end subroutine write_states

! -------------------------------------------------------------------------------------------------------------------------------- !
pure function doubleint2char(i) result(res)
  !! Writes the value i/2 to a character. If i is even, write i/2 as an '(I0)'.
  !! If i is odd, write i/2 as '(I0, "/", I0)'

  implicit none

  integer, intent(in) :: i
  character(:), allocatable :: res

  allocate(character(10) :: res)

  if(mod(i, 2) .eq.0) then
    write(res, '(I0)') i/2
    res = trim(res)
    return
  endif

  write(res, '(I0, "/", I0)') i, 2
  res = trim(res)

end function doubleint2char

! ================================================================================================================================ !
end module CDMSreader__readwrite
! ================================================================================================================================ !
