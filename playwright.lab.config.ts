import base from './playwright.config';

/** The same tests, in the browser that is already here. */
export default {
  ...base,
  use: {
    ...base.use,
    trace: 'off' as const,
    ...(process.env.E2E_BASE ? { baseURL: process.env.E2E_BASE } : {}),
    launchOptions: { executablePath: process.env.CHROMIUM ?? '/opt/pw-browsers/chromium' },
  },
};
