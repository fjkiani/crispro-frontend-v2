/**
 * Navbar - Top Navigation Bar (Desktop)
 *
 * Mobile navigation is handled by MobileNavbar (bottom bar)
 * This component handles desktop top bar with portal switcher, search and user actions
 */

import React, { useState, useCallback } from "react";
import { useLocation, useNavigate } from "react-router-dom";
import { useAuth } from "../context/AuthContext";
import { usePersona } from "../context/PersonaContext";
import {
  AppBar,
  Toolbar,
  Box,
  InputBase,
  IconButton,
  Button,
  ToggleButton,
  ToggleButtonGroup,
  useTheme,
  useMediaQuery,
  Typography,
} from '@mui/material';
import {
  Search as SearchIcon,
  AccountCircle as AccountIcon,
  Logout as LogoutIcon,
} from '@mui/icons-material';

const PORTAL_OPTIONS = [
  { value: 'oncologist', label: 'Physician / MTB Portal' },
  { value: 'patient', label: 'Patient Portal (AK)' },
  { value: 'researcher', label: 'Research Mode' },
];

const Navbar = () => {
  const navigate = useNavigate();
  const location = useLocation();
  const theme = useTheme();
  const isMobile = useMediaQuery(theme.breakpoints.down('md'));
  const { user, signOut } = useAuth();
  const { persona, setPersona, setPersonaOverride } = usePersona();
  const [searchQuery, setSearchQuery] = useState('');

  const applyPortal = useCallback((next) => {
    const setter = setPersonaOverride || setPersona;
    setter?.(next);
    const path = location.pathname || '';
    if (next === 'oncologist' && path.startsWith('/ayesha')) {
      navigate('/hospital/tumor-board');
    } else if (
      next === 'patient'
      && (path.startsWith('/hospital') || path.startsWith('/dashboard') || path.startsWith('/medical-records'))
    ) {
      navigate('/ayesha/journey');
    }
  }, [setPersona, setPersonaOverride, location.pathname, navigate]);

  const handleLogout = useCallback(async () => {
    try {
      await signOut();
      navigate('/login');
    } catch (error) {
      console.error('Logout failed:', error);
    }
  }, [signOut, navigate]);

  if (isMobile) {
    return null;
  }

  return (
    <AppBar
      position="sticky"
      elevation={0}
      sx={{
        bgcolor: 'background.paper',
        borderBottom: '1px solid',
        borderColor: 'divider',
        color: 'text.primary',
      }}
    >
      <Toolbar sx={{ gap: 2, px: 2 }}>
        <Box
          sx={{
            position: 'relative',
            borderRadius: 2,
            bgcolor: 'grey.100',
            '&:hover': { bgcolor: 'grey.200' },
            width: '100%',
            maxWidth: 320,
            display: { xs: 'none', sm: 'flex' },
            alignItems: 'center',
          }}
        >
          <IconButton type="button" sx={{ p: '10px', color: 'text.secondary' }} aria-label="search">
            <SearchIcon />
          </IconButton>
          <InputBase
            placeholder="Search MOAT tools..."
            value={searchQuery}
            onChange={(e) => setSearchQuery(e.target.value)}
            sx={{
              color: 'text.primary',
              width: '100%',
              '& .MuiInputBase-input': { p: 1, pl: 0 },
            }}
          />
        </Box>

        <ToggleButtonGroup
          data-testid="portal-mode-switcher"
          exclusive
          size="small"
          value={persona || 'researcher'}
          onChange={(_, next) => { if (next) applyPortal(next); }}
          aria-label="Portal mode switcher"
          sx={{
            display: { xs: 'none', md: 'flex' },
            '& .MuiToggleButton-root': {
              textTransform: 'none',
              fontWeight: 700,
              fontSize: '0.75rem',
              px: 1.25,
              py: 0.5,
            },
          }}
        >
          {PORTAL_OPTIONS.map((opt) => (
            <ToggleButton key={opt.value} value={opt.value}>
              {opt.label}
            </ToggleButton>
          ))}
        </ToggleButtonGroup>

        <Box sx={{ flexGrow: 1 }} />

        {user ? (
          <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
            <Typography variant="body2" color="text.secondary">
              {user.email || 'User'}
            </Typography>
            <IconButton onClick={handleLogout} size="small" sx={{ color: 'text.secondary' }}>
              <LogoutIcon />
            </IconButton>
          </Box>
        ) : (
          <Button variant="contained" onClick={() => navigate('/login')} startIcon={<AccountIcon />}>
            Login
          </Button>
        )}
      </Toolbar>
    </AppBar>
  );
};

export default Navbar;
