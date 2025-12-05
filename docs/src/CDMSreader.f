! CDMSreader: reads transition data from the CDMS and determines the average lifetimes of the involved states
! Copyright (c) 2024-2025 Josh Forer <j.forer@posteo.net>
! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
! The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE. Copyright (C) 2025 Josh Forer <j.forer@posteo.net>
! ================================================================================================================================ !
program main
! ================================================================================================================================ !

  use iso_fortran_env,       only: input_unit, output_unit
  use CDMSreader__types,     only: asymtop_state_hfs, asymtop_state_nohfs, asymtop_transition_hfs, asymtop_transition_nohfs
  use CDMSreader__readwrite, only: CDMS_readfile

  type(asymtop_state_hfs),        allocatable :: states_hfs(:)
  type(asymtop_state_nohfs),      allocatable :: states_nohfs(:)
  type(asymtop_transition_hfs),   allocatable :: transitions_hfs(:)
  type(asymtop_transition_nohfs), allocatable :: transitions_nohfs(:)


  call CDMS_readfile( input_unit, output_unit, return_hfs = .true., return_nohfs = .true. &
                    , states_hfs = states_hfs, states_nohfs = states_nohfs                &
                    , transitions_hfs = transitions_hfs, transitions_nohfs = transitions_nohfs)

! ================================================================================================================================ !
end program main
! ================================================================================================================================ !
