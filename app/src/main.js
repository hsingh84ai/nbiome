import { mount } from 'svelte';
// fonts bundled locally (no request to Google Fonts; needed for self-hosting)
import '@fontsource/source-sans-3/400.css';
import '@fontsource/source-sans-3/600.css';
import '@fontsource/source-serif-4/400.css';
import '@fontsource/source-serif-4/600.css';
import './app.css';
import App from './App.svelte';
export default mount(App, { target: document.getElementById('app') });
